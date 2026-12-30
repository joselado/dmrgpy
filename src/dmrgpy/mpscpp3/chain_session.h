#include <tuple>
#include <map> // Chain::MettsEigCache (Chain::metts_vev)
#include <algorithm> // std::next_permutation (four_correlation_tensor_sweep)
#include <random> // std::mt19937_64/std::discrete_distribution (Chain::metts_vev)
#include <cmath> // std::isnan (Chain::gs_energy_generalized's lam0 sentinel)
#include <limits> // std::numeric_limits<double>::quiet_NaN() (ditto)
#include <stdexcept> // std::invalid_argument/runtime_error, which name the wrong
                     // input; ITensor's own Error() is an exception too
                     // (itensor_error.h), with a message of the library
#include <functional> // std::function (Chain::vx_build_linear_map's own action callback)

// TDVP/tdvp.h and TDVP/basisextension.h are quoted includes, so they
// resolve relative to this file's own directory (mpscpp3/) with no
// Makefile/include-path change needed. mpscpp3-only: TDVP/ has no v2
// counterpart (mpscpp2's Chain has no TDVP methods at all), so
// tdvp_step()/quench_tdvp()/evolve_and_measure_tdvp()/
// global_subspace_expand() below only exist in this file. tdvp_step()'s
// num_center parameter selects one-site (1) or two-site (2, the default)
// TDVP; two-site TDVP grows bond dimension via SVD the same way two-site
// DMRG does, so global_subspace_expand() (the Krylov-subspace
// basis-enrichment scheme of arXiv:2005.06104/Phys. Rev. B 102, 094315, as
// TDVP/basisextension.h's addBasis() implements it, run since 2026-12-10
// through dmrgpy's own corrected copy gse_add_basis() below) is what lets
// one-site TDVP grow bond dimension instead -- see TDVP/README.md for the
// algorithm. basisextension.h stays included as it came (its includes
// are shared with the rest of this file), and addBasis() is no longer
// called.
#include "TDVP/tdvp.h"
#include "TDVP/basisextension.h"
#include "fastlocal.h" // the local products of DMRG and TDVP on plain arrays
#include "cbe.h" // controlled bond expansion, a port of pyitensor/cbe.py
#include "sketch.h" // compressed sums of MPO-MPS products, pyitensor/sketch.py
#include "qnsketch.h" // the same inside the charge blocks of a conserved sector
#include "operator_set.h" // a sum of MPO terms kept as a set, pyitensor/mposet.py
#include <chrono> // the seconds of a variational correction-vector sweep

// Port of mpscpp2/chain_session.h to the ITensor v3 API. The Chain class's
// public methods, semantics, and preserved-not-fixed quirks (see
// evoloperator()'s note below) are unchanged from the v2 session/handle
// model -- only the ITensor-library calls themselves are updated:
//
//  - IQTensor/IQIndex no longer exist in v3 (merged into ITensor/Index, QN
//    blocks now live directly on the Index); this actually *simplifies* a
//    couple of spots that relied on IQTensor<->ITensor conversions in v2
//    (e.g. bond_entropy's "ITensor twosite = psi.A(b)*psi.A(b+1)" is a
//    trivial same-type multiplication now, not a cross-type one).
//  - exactApplyMPO(K,x,args)/fitApplyMPO(psi,K,res,args) were unified into
//    a single applyMPO(): applyMPO(K,x,args) (Method="DensityMatrix" by
//    default) replaces exactApplyMPO, and applyMPO(K,x,x0,args) (Method
//    defaults to "Fit" when a guess x0 is given) replaces fitApplyMPO's
//    in-place res-as-initial-guess pattern used here (every fitApplyMPO
//    call in this file is of the form fitApplyMPO(psi,K,psi,args), i.e.
//    the guess is the same state being updated, so it maps directly to
//    applyMPO(K,psi,psi,args)). v2's "older interface" exactApplyMPO(x,K,args)
//    (reversed argument order) has no v3 equivalent, so every such call
//    site below has its arguments swapped back to the canonical (K,x) order.
//  - overlap()/overlapC() still exist in v3 but only as deprecated wrappers
//    around inner()/innerC() (same signatures); this file uses inner/innerC
//    directly -- except plain inner() (unlike v2's overlap(), and unlike
//    innerC()) throws outright ("Cannot use inner(...) with complex
//    MPS/MPO, use innerC(...) instead") the moment either operand is
//    complex-valued. Since MOTerm::coef is always Cplx, any MPO/MPS built
//    from Python-supplied terms is complex-typed even when every
//    coefficient's imaginary part is exactly 0 (confirmed directly: the
//    KPM dynamical correlator path aborts here in same_mps() once wf0_
//    picks up a complex-but-real-valued MPO application upstream). Every
//    "Re[<x|y>]" use below goes through innerC(...).real() instead of
//    plain inner(...) so it works regardless of realness.
//  - Args "Maxm" still works (auto-forwarded to "MaxDim" with a deprecation
//    warning) but this file uses "MaxDim" directly.
//  - IndexType Site/Link selectors for prime()/swapPrime() don't exist in
//    v3 (tags replaced IndexType); this file selects "Site" by the concrete
//    physical Index (sites_.si(site), always tagged "Site" by every site
//    class used here) and "Link" by TagSet("Link").
//  - trace_operator() no longer needs to build an explicit identity MPO to
//    compute <Id|A> = Tr[A]; v3 provides traceC(A) directly.
//
// See the KPMResult/ExcitedResult/TimeEvolutionResult comments in
// mpscpp2/chain_session.h for what each struct mirrors on the old
// file-based backend -- unchanged here, not repeated.
struct KPMResult
    {
    std::vector<std::complex<double>> moments;
    double emin, emax, scale;
    int num_polynomials;
    };

// Diagnostics from Chain::kpm_energy_truncate() -- see that method's own
// comment for what each field means (Eqs. 40-41 of the paper cited
// there).
struct KPMTruncStats
    {
    double avg_truncated_weight;
    double state_change_norm;
    };

struct ExcitedResult
    {
    std::vector<double> energies;
    std::vector<double> fluctuations;
    std::vector<MPS> wavefunctions;
    };

struct TimeEvolutionResult
    {
    std::vector<std::complex<double>> correlator;
    MPS final_wf;
    };

struct NHDMRGResult
    {
    std::complex<double> energy;
    MPS psil, psir;
    };

// C++ port of pyitensor/idmrg.py's IDMRGResult -- see
// Chain::idmrg_ground_state's own doc comment for the algorithm and the
// scope this port covers. Deliberately carries only the scalar summary:
// the converged *state* (unit cell, growth environments, final local
// superblock) lives on the Chain itself as a private snapshot, exactly
// like VumpsResult's, so idmrg_onsite_expectation/
// idmrg_two_point_correlator/idmrg_local_excitation_gap read it from
// there rather than through Python.
struct IdmrgResult
    {
    double density = 0.0; // converged (or best-so-far) energy per site
    bool converged = false;
    int niter_done = 0; // macro-iterations actually run
    };

// C++ port of pyitensor/vumps.py's VUMPSResult -- the converged (or
// best-effort) mixed-gauge ground state at a fixed bond dimension D, in
// the thermodynamic limit. See Chain::vumps_ground_state's own doc
// comment (and this file's own "-- VUMPS / excitation ansatz private
// helpers --" section, near idmrg_make_W_end) for why this whole
// feature -- unlike idmrg_ground_state above -- is implemented as plain
// dense row-major arrays closed over LAPACK (itensor::zgeev_wrapper/
// zheev_wrapper/zgesv_wrapper/zgesvd_wrapper) rather than ITensor
// tensor-network objects: d_g (the grouped supersite's own physical
// dimension) and D are always small enough here (n_uc<=2, reach<=1
// bonds -- see vumps_is_reach_one) that this is both simpler and
// far less risky than re-deriving VUMPS's already extremely subtle
// fixed-point/gauge bookkeeping (see pyitensor/vumps.py's and
// pyitensor/idmrg_excitations.py's own module docstrings -- eight
// independent investigation passes were needed to get the tangent-space
// excitation ansatz right against ITensor-style Index-based tensors the
// first time) against ITensor v3's Index/IndexSet machinery a second
// time. Only the ground-state energy density is exposed here -- no
// vev/correlator (VUMPSResult has no per-sublattice U_list, same
// documented limitation pyitensor.vumps.VUMPSResult already carries).
struct VumpsResult
    {
    double e0 = 0.0; // converged (or best-so-far) energy per PHYSICAL site
    bool converged = false;
    int niter_done = 0; // VUMPS outer iterations actually run, at the FINAL bond dimension
    double gauge_mismatch = 0.0; // final ||AC-AL@C||+||AC-C@AR||, normalized -- see vumps_gauge_mismatch
    };

// A converged/summed VUMPS-mixed-gauge uniform iMPS with no ground-state-
// specific bookkeeping -- C++ analogue of pyitensor/vumps.py's own
// UniformMPS, returned by Chain::vumps_apply_mpo/vumps_imps_sum. Load into
// a Chain's own snapshot via Chain::vumps_load_uniform_state to make
// vumps_onsite_expectation/vumps_two_point_correlator (or a further
// apply_mpo/imps_sum call) see it -- see those methods' own comments.
struct VumpsUniformResult
    {
    int D = 0, d_g = 0;
    std::vector<Cplx> AL, AR, C, AC; // (D,d_g,D)/(D,d_g,D)/(D,D)/(D,d_g,D), row-major
    Cplx eta = Cplx(0,0); // norm diagnostic, see vx_canonicalize_n1's own comment
    };

// -- Internal (never exposed to Python) VUMPS/excitation-ansatz plumbing
// structs -- see Chain's own "-- VUMPS / excitation ansatz private
// helpers --" section (near idmrg_make_W_end) for how each is used; kept
// as plain top-level structs, exactly like IdmrgChan/IdmrgBond/IdmrgOnsite/
// IdmrgAutomatonRow above, rather than nested classes.

// One reach-1 bond's own automaton content after grouping: mat_a (the
// S->pending transition, applied at the bond's "earlier" site) and mat_b
// (pending->F, "later" site), both (d_g,d_g) row-major, M[i,o] convention
// -- C++ analogue of pyitensor idmrg_excitations._pending_channels' own
// per-channel tuple.
struct PendingChan
    {
    std::vector<Cplx> mat_a, mat_b;
    };

// A PendingChan plus its own precomputed one-more-site bond content
// (Lvec_a/Rvec_b, each (D,D)) -- C++ analogue of pyitensor/vumps.py's own
// _precompute_bond_environments per-channel tuple.
struct PendingBondEnv
    {
    std::vector<Cplx> mat_a, mat_b, Lvec_a, Rvec_b;
    };

// A VUMPS starting point (AL,AR: (D,d_g,D); C: (D,D)) -- see
// Chain::vumps_random_init/vumps_grow_init.
struct VumpsInit
    {
    std::vector<Cplx> AL, AR, C;
    };

// One full vumps_single_run() attempt's own result.
struct VumpsRunResult
    {
    std::vector<Cplx> AL, AR, C, GL, GR;
    double e_cell = 0.0;
    bool converged = false;
    int niter = 0;
    double mismatch = 0.0;
    };

// One outer-iteration's own environment build (Chain::vumps_build_environments).
struct VumpsEnv
    {
    std::vector<Cplx> GL, GR;
    double e_cell = 0.0;
    std::vector<PendingBondEnv> bond_envs;
    };

// How tightly the next VUMPS iteration solves its inner problems -- C++ twin
// of pyitensor/vumps.py's _InnerTolerance, see it for the reasons. Lanczos
// and the environments run at 1e-3 of the gauge mismatch of the last
// iteration, and only the mismatch of a tight iteration, whose solves are at
// their final tolerance, can end the run.
struct VumpsInnerTolerance
    {
    double tol, ratio = 1e-3;
    int left, since = 0;
    double low = std::numeric_limits<double>::infinity();
    bool tight;
    double lanczos = 0.0; // residual tolerance of the two local solves
    double rtol = -1.0;   // relative tolerance of GL and GR, < 0 when tight

    VumpsInnerTolerance(double tol_, int maxiter)
        : tol(tol_), left(maxiter), tight(maxiter<=1)
        { set(low); }

    void
    set(double mismatch)
        {
        double eta = std::min(1e-4,ratio*mismatch);
        lanczos = tight ? tol/10.0 : std::max(tol/10.0,eta);
        rtol = tight ? -1.0 : std::max(1e-12,eta);
        }

    // Takes the mismatch of the iteration just done; true when converged.
    bool
    update(double mismatch)
        {
        if (tight && mismatch < tol) return true;
        // below the tolerance of the solves that gave it, a mismatch says
        // nothing: ask again with a tight iteration
        bool blind = !tight && mismatch <= lanczos;
        --left;
        tight = blind || left <= 1 || mismatch <= 10*tol;
        if (!blind)
            {
            if (mismatch < low) { low = mismatch; since = 0; }
            else if (++since >= 10) { ratio *= 0.1; low = mismatch; since = 0; }
            }
        set(mismatch);
        return false;
        }
    };

// The last steps of a VUMPS run that stalls -- C++ twin of the state of
// pyitensor/vumps.py's _StallAccelerator, see it for the reasons. The work is
// in Chain::vumps_accelerate.
struct VumpsStall
    {
    static constexpr double max_mismatch = 1e-6;
    static constexpr size_t lag = 20, depth = 8;
    struct Step { double mismatch; std::vector<Cplx> res, flat; };
    std::vector<double> mismatches;
    std::vector<Step> steps;
    };

// The environments of the last VUMPS iteration, the starts of the next two
// solves, and the relative tolerance asked of them (< 0 is the final one).
struct VumpsWarm
    {
    std::vector<Cplx> GL, GR;
    double rtol = -1.0;
    };

// The attempts of one rung of the D-ramp -- C++ twin of pyitensor/vumps.py's
// _rung_settings, _rung_settled and _better_attempt, see them for the
// reasons.
struct VumpsRung
    {
    bool final_rung;
    double agree, tol;
    int maxiter;
    int nstart;    // attempts of this rung
    bool stops;    // whether settled() may end it before nstart
    std::vector<std::pair<double,bool>> done; // (e_cell, converged)

    // At D of 1 and 2 at least 10 attempts and no early stop, see
    // _rung_attempts in pyitensor/vumps.py
    VumpsRung(int D, bool final_, int nrestarts, double tol_, int maxiter_, double unit)
        : final_rung(final_), agree(1e-9*unit),
          tol(final_ ? tol_ : std::max(tol_,1e-6)),
          maxiter(final_ ? maxiter_ : std::max(maxiter_/2,std::min(maxiter_,50))),
          nstart(D<=2 ? std::max(10,nrestarts)
                      : (final_ ? nrestarts : std::min(nrestarts,3))),
          stops(D>2)
        { }

    // Two converged attempts share the lowest energy of the rung.
    bool
    settled() const
        {
        if (done.empty() || !stops) return false;
        double low = done[0].first;
        for (auto const& a : done) low = std::min(low,a.first);
        int n = 0;
        for (auto const& a : done) if (a.second && a.first <= low+agree) ++n;
        return n >= 2;
        }

    // Whether run a is preferred to run b.
    template <typename Run>
    bool
    better(Run const& a, Run const& b) const
        {
        if (a.converged != b.converged)
            {
            Run const& conv = a.converged ? a : b;
            Run const& other = a.converged ? b : a;
            if (final_rung || !(conv.e_cell-other.e_cell > agree
                                && other.mismatch < 1e-2))
                return a.converged;
            }
        return a.e_cell < b.e_cell;
        }
    };

// A channel-resolved (D,D)-per-channel map {S,F,pending[0],pending[1],...}
// -- C++ analogue of pyitensor idmrg_excitations._build_GBL/_build_GBR's
// own dict return value, kept as an explicit struct here (no dict
// container needed: only ever S/F/pending, exactly the channel layout
// vumps_pending_channels already enumerates).
struct VumpsChannelMap
    {
    std::vector<Cplx> S, F;
    std::vector<std::vector<Cplx>> pending;
    };

// One momentum's channel resolvent: the regularized (I - phase*T + P)
// map Chain::vx_regularized_solve solves, kept TOGETHER with its LU
// factorization so that every solve at that momentum shares one
// factorization -- C++ analogue of pyitensor idmrg_excitations.
// _channel_resolvent's own returned solve-callable and of the lu_cache
// closed over inside it. Plain data, like every other struct here: the
// building and the solving are Chain::vx_resolvent_build/
// vx_resolvent_solve, which need Chain's own static transfer helpers.
// `factored` is false above Chain::vx_resolvent_dense_max_, where no
// matrix is ever formed and each solve runs matrix-free instead.
struct VxResolvent
    {
    int D = 0;
    Cplx phase = Cplx(1.0,0.0);
    bool from_left = true;
    bool add_projector = false;
    std::vector<Cplx> E;                  // the transfer tensor T is built on
    std::vector<Cplx> proj_out, proj_in;  // the phase==1 regularizing projector
    bool factored = false;
    std::vector<Cplx> lu;                 // (D*D,D*D) row-major LU factors
    std::vector<int> piv;
    };

// Chain::td_dynamical_correlator_window's own return value: S(x,t) =
// <psi0|A_x exp(-iHt)B_0|psi0> for every t=ts[it], x=xs[ix] -- S is flat
// row-major, S[it*xs.size()+ix]. The k,omega Fourier transform is done on
// the Python side (infinitechain.py), reusing timedependent.py's own
// _fourier_transform_correlator exactly as the pyitensor backend already
// does for this same submode -- see td_dynamical_correlator_window's own
// comment for why.
struct TdWindowResult
    {
    std::vector<double> ts;
    std::vector<int> xs;
    std::vector<std::complex<double>> S;
    };

// A finite-state-automaton "channel" at one sublattice position, in the
// exact sense idmrg.py's own _build_automaton docstring documents: "S"
// (start, kind=0) self-loops via Id and is the only channel a new 2-site
// term may start from; "F" (accumulator, kind=1) self-loops via Id
// (picking up onsite terms) and receives completed pending channels;
// kind=2 is a "pending" channel for a still-open multi-site term, identified
// by (bond_index, r) exactly as in the Python port.
struct IdmrgChan
    {
    int kind; // 0=S, 1=F, 2=pending
    int bond_index; // valid iff kind==2
    int r; // valid iff kind==2
    };

// A classified term on two or more sites (idmrg.py's "bonds" dict), rel_a
// and rel_b being its first and last one -- mat_a/mat_b are
// dense, row-major (d*d)-sized operator matrices in the same (in,out)
// convention as ITensor's own SiteSet::op() (see idmrg_op_dense).
// mats_mid[k] is the matrix on site rel_a+1+k: the term's own operator
// there, else "F" while a Jordan-Wigner string is open, else Id
// (set by idmrg_classify_terms, consumed by idmrg_build_row).
struct IdmrgBond
    {
    int rel_a, rel_b;
    std::vector<Cplx> mat_a, mat_b;
    std::vector<std::vector<Cplx>> mats_mid;
    Cplx coef;
    };

// A classified 1-site (onsite) term (idmrg.py's "onsite" list entries).
struct IdmrgOnsite
    {
    int rel;
    Cplx coef;
    std::vector<Cplx> mat;
    };

// The precomputed, dense transition-matrix content for one sublattice
// position p's automaton tensor -- idmrg.py's own W_bulk[p], but kept as
// plain data (never a persistent ITensor, see idmrg_ground_state's own
// comment for why) so a fresh ITensor with fresh Index objects can be
// built from it on demand. flat[(li*right_n+ri)*d*d + s_in*d + s_out] is
// the (s_in,s_out) matrix element of the li->ri channel transition (all
// zero, i.e. absent from the automaton, unless idmrg_build_row's own
// transition rules set it).
struct IdmrgAutomatonRow
    {
    int p, d, left_n, right_n;
    std::vector<Cplx> flat;
    };

// The bytes the Krylov basis of one Chain::lanczos_fom call may hold, the
// C++ copy of pyitensor/implicit.py's FOM_BASIS_BYTES; past it the
// update is summed by a second pass of the recurrence. Process-global so
// that a test can force that route (bindings.cc's set_fom_basis_bytes).
inline long&
fom_basis_bytes()
    {
    static long bytes = 1L<<28;
    return bytes;
    }

// The largest relative residual of the local Lanczos solves of
// Chain::resolvent_solve for a Hermitian H, the C++ copy of
// pyitensor/resolvent.py's LOCAL_TOL, where the measurements are
// (bindings.cc's set_resolvent_local_tol). The residual is 1e-6 tol
// within [1e-10, this], as resolvent.local_tolerance; the GMRES of a
// non-Hermitian H keeps 1e-10.
inline double&
resolvent_local_tol()
    {
    static double tol = 1E-8;
    return tol;
    }

// Whether Chain::resolvent_correlator starts a solve from the solution at
// the neighbouring z before it, the C++ copy of pyitensor/resolvent.py's
// WARM_START (bindings.cc's set_resolvent_warm_start).
inline bool&
resolvent_warm_start()
    {
    static bool on = true;
    return on;
    }

// The Jackson-kernel resolution calibration, the C++ copy of
// algebra/kpm.py::polynomials_for_broadening (which carries the relation
// this solves, the measurements behind the constant, and why the floor is
// there). half_width is the physical half-width of the interval the
// spectrum was rescaled onto, so that a Chebyshev line comes out at
// FWHM = 2*delta at the centre of the band, the width the resolvent
// submodes give for the same delta. The constant is 2*sqrt(2*ln(2))*pi.
// Both KPM entry points below used to take
// round((emax-emin)/delta)*kpm_n_scale instead, which is about 1.6*delta,
// while the ED route took its own third rule -- open item O2 of the
// 2026-09 audit.
static inline int kpm_polynomials_for_broadening(double half_width,
                                                 double delta, int n_scale)
    {
    const double jackson_fwhm_factor = 7.3978603334259664;
    int npol = int(std::round(jackson_fwhm_factor*half_width/(2.0*delta)));
    npol *= (n_scale>0 ? n_scale : 1);
    return npol<16 ? 16 : npol;
    }


// The global subspace expansion, dmrgpy's own copy of TDVP/basisextension.h's
// addBasis()/addBasisWorker()/denmatSumDecomp() (right-to-left sweep, one
// centre), which Chain::global_subspace_expand calls since 2026-12-10. The
// vendored file stays as it came. pyitensor/gse.py is the same construction
// and its module docstring ("Which directions are kept") the reference.
//
// The vendored worker takes the new directions from the eigenvectors of
// the companions' density matrix projected onto the complement of the
// state's own basis U1, truncated relative to the trace of the PROJECTED
// matrix. Near an eigenstate that matrix is rounding noise of order
// eps*|rho2|, its eigenvectors mix U1 into the complement, and they were
// kept: on a 6-site spin-1 ground state A A^dagger came out 0.5 off the
// identity, bonds of 55 where the space holds 3, and 1-F up to 0.14, so
// TDVP_GSE at its default cutoff was 3e-2 to 1e-1 off ED in 4 of 8 runs
// (2026-12-10 audit). Here
//  - the discarded weight is still measured against the trace of the
//    projected matrix, but no eigenvalue at or below GSE_NOISE_FLOOR
//    times the norm of the UNPROJECTED one is kept
//    (gse_new_direction_count); a base on the unprojected trace drops
//    weak genuine directions in an ordinary quench, and one-site TDVP
//    then depends on rounding (measured on "python", not taken);
//  - the kept vectors are projected out of U1 twice, and replaced by the
//    left singular vectors of singular value above 1/2 when they are then
//    not orthonormal to GSE_ORTH_TOL;
//  - the largest |A A^dagger - 1| of an enlarged tensor is returned for
//    the certificate of Chain::global_subspace_expand.
static double const GSE_NOISE_FLOOR = 100*std::numeric_limits<double>::epsilon();
static double const GSE_ORTH_TOL = 1E-12;
static double const GSE_FIDELITY_TOL = 1E-12;
static double const GSE_ISOMETRY_TOL = 1E-10;

// How many of the leading eigenvectors of the projected density matrix to
// keep: the smallest eigenvalues are dropped while their sum stays at or
// below cutoff times the sum of all of them (truncate() with a relative
// cutoff, as the vendored worker), and none at or below
// GSE_NOISE_FLOOR*norm_rho2, the norm of the unprojected matrix, is kept.
// pyitensor/gse.py's _new_direction_count is the same rule.
static inline long
gse_new_direction_count(std::vector<double> lam, double norm_rho2,
                        double cutoff)
    {
    for (auto& x : lam) if (x < 0) x = 0;
    std::sort(lam.begin(),lam.end(),std::greater<double>());
    long n = long(lam.size());
    double total = 0.0;
    for (auto x : lam) total += x;
    long dropped = 0;
    double tail = 0.0;
    for (long i=n-1; i>=0; --i)
        {
        tail += lam[i];
        if (tail <= cutoff*total) ++dropped;
        else break;
        }
    long above = 0;
    for (auto x : lam) if (x > GSE_NOISE_FLOOR*norm_rho2) ++above;
    return std::max(0L,std::min(n-dropped,above));
    }

// One bond of the right-to-left sweep: denmatSumDecomp(...,Fromright)
// with the three changes above. Bs.front() is the state's frontier
// tensor, Bs[1..] the companions'. bond_maxdim>0 caps the enlarged bond.
static inline void
gse_bond_step(std::vector<MPS> const& psis, MPS& res, std::vector<ITensor>& Bs,
              int b, double cutoff, int bond_maxdim, bool quiet, double& iso_err)
    {
    auto [V1,S1,U1] = svd(Bs.front(),leftLinkIndex(res,b));
    auto& newoc = res(b-1);
    auto& activeInds = Bs.front().inds();
    auto cinds = stdx::reserve_vector<Index>(activeInds.r());
    for (auto& I : activeInds)
        if (!hasIndex(newoc,I)) cinds.push_back(I);
    auto [cmb,mid] = combiner(std::move(cinds));

    if (dim(mid) <= dim(commonIndex(U1,S1)))
        {
        res.ref(b) = U1;
        if (!quiet) printfln("GSE: at bond %d, already the whole space.",b);
        }
    else
        {
        ITensor rho2;
        auto psi = psis.begin();
        for (auto B=Bs.begin()+1; B!=Bs.end(); ++B, ++psi)
            rho2 += prime(*B)*dag(prime(*B,leftLinkIndex(*psi,b)));
        rho2.swapPrime(0,1);
        U1 *= cmb;
        rho2 *= cmb;
        cmb.prime();
        cmb.dag();
        rho2 *= cmb;
        cmb.noPrime();

        auto proj2 = toDense(delta(dag(mid),prime(mid)))-dag(U1)*prime(U1,mid);
        auto normrho2 = norm(rho2);
        rho2 *= mapPrime(proj2,0,2);
        rho2 *= proj2;
        rho2.mapPrime(2,0);
        rho2.swapPrime(0,1);
        auto normPrho2P = norm(rho2);

        bool added = false;
        if (normrho2 > 0 && normPrho2P/normrho2 >= 1E-12)
            {
            ITensor U2, D2;
            auto spec = diag_hermitian(rho2,U2,D2,{"Truncate",false});
            auto ev = spec.eigsKept();
            std::vector<double> lam;
            for (auto j : range(ev)) lam.push_back(ev(j));
            long keep = gse_new_direction_count(lam,normrho2,cutoff);
            // the enlarged bond, the state's own rank plus the new
            // directions, is capped at bond_maxdim (pyitensor/gse.py's
            // `room`); the bond is never truncated afterwards, so the
            // directions kept are the Krylov ones
            if (bond_maxdim > 0)
                keep = std::min(keep, std::max(0L,
                        long(bond_maxdim) - long(dim(commonIndex(U1,S1)))));
            if (keep>0 && keep<long(lam.size()))
                {
                U2 = ITensor(); D2 = ITensor();
                diag_hermitian(rho2,U2,D2,{"Truncate",true,"MaxDim",int(keep),
                                           "Cutoff",-1.0});
                }
            if (keep>0)
                {
                U2.dag();
                auto i2 = commonIndex(U2,D2);
                for (int pass=0; pass<2; ++pass) U2 -= U1*(dag(U1)*U2);
                auto G = dag(U2)*prime(U2,i2);
                if (norm(G-toDense(delta(dag(i2),prime(i2)))) > GSE_ORTH_TOL)
                    {
                    ITensor X(mid), S, Y;
                    auto sspec = svd(U2,X,S,Y,{"Cutoff",0.25,"AbsoluteCutoff",true});
                    if (sspec.eigsKept()(0) > 0.25)
                        {
                        U2 = X;
                        i2 = commonIndex(X,S);
                        }
                    else keep = 0;
                    }
                if (keep>0)
                    {
                    auto i1 = commonIndex(U1,S1);
                    auto sumind = Index(dim(i1)+dim(i2),"Link");
                    sumind.setDir(i1.dir());
                    ITensor expand1,expand2;
                    plussers(i1,i2,sumind,expand1,expand2);
                    auto U = U1*expand1+U2*expand2;
                    res.ref(b) = cmb*U;
                    auto Gr = dag(res(b))*prime(res(b),sumind);
                    iso_err = std::max(iso_err,
                        norm(Gr-toDense(delta(dag(sumind),prime(sumind)))));
                    added = true;
                    }
                }
            }
        if (!added)
            {
            res.ref(b) = cmb*U1;
            if (!quiet) printfln("GSE: at bond %d, no new direction.",b);
            }
        }

    // the frontier tensors of the next bond
    Bs.front() *= dag(res(b));
    Bs.front() *= res(b-1);
    auto psi = psis.begin();
    for (auto B=Bs.begin()+1; B!=Bs.end(); ++B, ++psi)
        {
        (*B) *= dag(res(b));
        (*B) *= (*psi).A(b-1);
        }
    }

// addBasis(): the krylov_order-1 normalized companions H^k phi, each
// applied with the cutoff (maxdim<=0) or at bond dimension maxdim, then the
// right-to-left sweep of gse_bond_step, every enlarged bond capped at
// bond_maxdim (<=0: no cap). Returns the largest isometry error.
// The sketched companions draw from `stream` when the caller has one
// (Chain::begin_sketch_stream), else from one generator of seed 0 per call.
// Whether a link of the two states has its arrow the other way round. It
// follows from the route that made the state (MPS::position(), or the
// density matrices of applyMPO), and ITensor's sum() of two states centered
// on one site takes the arrows of the first: with different ones it reads a
// block that does not exist, and the process stops (the KPM recursion with
// the energy truncation in a sector, 2026-12-23).
static inline bool
arrows_differ(MPS const& a, MPS const& b)
    {
    for (int j=1;j<length(a);++j)
        {
        auto la = linkIndex(a,j), lb = linkIndex(b,j);
        if (la && lb && la.dir()!=lb.dir()) return true;
        }
    // the charge of the sector sits on the centre, which ITensor's sum does
    // not move to a common site when both states are in a canonical form
    for (int j=1;j<=length(a);++j) if (div(a(j))!=div(b(j))) return true;
    return false;
    }

// the same gauge sweeps on every state, so the same arrows
static inline void
common_arrows(MPS& x)
    {
    x.position(1); x.position(length(x)); x.position(1);
    }

// ITensor's sum() of a zero state of a sector (state_vanishes() in cbe.h)
// with another state fails ("div(T1) must equal div(T2)"). These leave a zero
// state out. Dense states go to sum() as they are.
static inline MPS
sum_states(MPS const& a, MPS const& b, Args const& args)
    {
    if (hasQNs(a(1)) || hasQNs(b(1)))
        {
        if (state_vanishes(b)) return a;
        if (state_vanishes(a)) return b;
        QN qa, qb;
        for (int j=1;j<=length(a);++j) { qa += div(a(j)); qb += div(b(j)); }
        if (qa!=qb) // ITensor stops the process there
            throw std::invalid_argument("a sum of states of two different sectors "
                "has no place on the sites of a conserved sector. Bring the states "
                "to dense sites first, with chain.promote_mps().");
        if (arrows_differ(a,b))
            {
            auto x = a, y = b;
            common_arrows(x); common_arrows(y);
            return sum(x,y,args);
            }
        }
    return sum(a,b,args);
    }

static inline MPS
sum_states(std::vector<MPS> const& terms, Args const& args)
    {
    if (!hasQNs(terms.at(0)(1))) return sum(terms,args);
    std::vector<MPS> kept;
    for (auto const& x : terms) if (!state_vanishes(x)) kept.push_back(x);
    if (kept.empty()) return terms[0];
    if (kept.size()==1) return kept[0];
    // pairs, as ITensor's sum of a list, each pair with its own check: a
    // sum has its centre on site 1, and the terms left may have it elsewhere
    while (kept.size()>1)
        {
        std::vector<MPS> next;
        for (std::size_t k=0;k+1<kept.size();k+=2)
            next.push_back(sum_states(kept[k],kept[k+1],args));
        if (kept.size()%2==1) next.push_back(kept.back());
        kept = next;
        }
    return kept[0];
    }

static inline double
gse_add_basis(MPS& phi, MPO const& H, int krylov_order, double cutoff,
              int maxdim, int bond_maxdim, bool quiet, bool use_sketch=false,
              std::mt19937_64* stream=nullptr)
    {
    auto psis = std::vector<MPS>(krylov_order-1);
    std::mt19937_64 own(0);
    std::mt19937_64& rng = stream ? *stream : own;
    double h2 = 0.0; // on QN indices the mean of H^2 over the space
    if (hasQNs(phi))
        {
        h2 = cbe::mpo_frobenius2(H);
        for (int j=1; j<=length(phi); ++j) h2 /= dim(siteIndex(phi,j));
        }
    for (int i=0; i<krylov_order-1; ++i)
        {
        auto args1 = maxdim>0
            ? Args("Method=","DensityMatrix","MaxDim=",maxdim,"Nsweep=",2)
            : Args("Method=","DensityMatrix","Cutoff=",cutoff,"Nsweep=",2);
        MPS const& last = i==0 ? phi : psis.at(i-1);
        // a zero vector (phi an eigenstate at eigenvalue 0, or a nilpotent
        // H) has no block on QN indices, and the apply would throw. Its
        // density matrix has a rounding of about 1e-16 of <H^2>, so a
        // vector of less weight is noise there.
        if (h2>0 && !(std::abs(innerC(H,last,H,last))
                      > 1E-15*h2*std::abs(innerC(last,last))))
            {
            psis.resize(i);
            break;
            }
        if (use_sketch) // the same truncation, linear in the bond dimension of H
            psis.at(i) = sketch::compress_sum({{1.0,&H,&last}},
                    maxdim>0 ? maxdim : 1000000, maxdim>0 ? 0.0 : cutoff, rng);
        else
            {
            psis.at(i) = applyMPO(H,last,args1);
            psis.at(i).noPrime();
            }
        // unit weight in the density matrix, as addBasis's DoNormalize;
        // a zero companion (phi an eigenvector at eigenvalue 0) is left
        // as it is, where MPS::normalize() would abort
        double nrm = std::sqrt(std::abs(innerC(psis.at(i),psis.at(i))));
        if (nrm > 0) psis.at(i) *= 1.0/nrm;
        }
    if (psis.empty()) return 0.0;
    int N = length(phi);
    for (auto& p : psis) p.position(N);
    phi.position(N);

    auto Bs = std::vector<ITensor>(psis.size()+1);
    Bs.front() = phi(N);
    for (size_t k=0; k<psis.size(); ++k) Bs[k+1] = psis[k].A(N);
    double iso_err = 0.0;
    for (int b=N; b>1; --b)
        gse_bond_step(psis,phi,Bs,b,cutoff,bond_maxdim,quiet,iso_err);
    phi.Aref(1) = Bs.front();
    return iso_err;
    }


// How Chain's METTS loops evolve a product state by beta/2: TDVP steps
// (the default, `steps` empty) or the implicit steps of a logarithmic grid
// (imaginarytime.py, arXiv:2606.02930), one entry of `steps` per step, each
// the list of betas of Chain::implicit_step. At namespace scope because a
// nested struct with default member initializers cannot be a default
// argument of a member function of its enclosing class.
struct ImplicitPlan
    {
    std::vector<std::vector<Cplx>> steps;
    double shift = 0.0;
    bool shift_energy = false;
    int nsweeps = 1;
    double tol = 1E-10;
    int krylov = 10;
    int maxiter = 100;
    };

class Chain
    {
    public:
    explicit Chain(std::vector<int> const& site_types)
        : sites_(SpinX(site_types)), site_types_(site_types), dense_sites_(sites_)
        { }

    int
    num_sites() const { return sites_.length(); }

    // Local Hilbert-space dimension at a (1-based) site, e.g. for reshaping
    // reduced_dm()'s flat output without any float-precision guessing.
    int
    site_dim(int site) const { return dim(sites_.si(site)); }

    MPS
    random_mps() const { return default_mps(); }

    // -- CLIK-MPS helpers, for cliksession.py, the v3 driver of
    // get_krylov_spectrum() and Lindblad_Chain (pyitensor/clik.py and
    // pyitensor/vectorize.py are the reference). Dense indices only.

    // The two random starts of the real and the complex branch, bond
    // dimension m, Gaussian tensors from a std::mt19937_64 seeded with
    // `seed`, so that a run is reproducible as clik.py's rng-seeded
    // randomMPS is. Not ITensor's randomMPS(): its randomOrthog() draws
    // from std::random_device, which no seed reaches, and seedRNG(0) is a
    // no-op besides, so the starts changed from run to run.
    std::vector<MPS>
    clik_random_starts(int m, int seed) const
        {
        reject_sector("get_krylov_spectrum");
        int mm = m<1 ? 1 : m;
        std::mt19937_64 gen((unsigned long long)seed);
        auto first = seeded_random_mps(mm,gen);
        auto second = seeded_random_mps(mm,gen);
        return {first,second};
        }

    // The product state with local vector vecs[j-1] on site j (bond
    // dimension 1), pyitensor/metts.py's product_state().
    MPS
    product_mps(std::vector<std::vector<Cplx>> const& vecs) const
        {
        reject_sector("product_mps");
        int n = sites_.length();
        if ((int)vecs.size()!=n)
            throw std::invalid_argument("Chain::product_mps: one local vector per site is needed");
        std::vector<ITensor> site_vectors;
        for (int j=1;j<=n;j++)
            {
            auto s = sites_.si(j);
            if ((int)vecs[j-1].size()!=dim(s))
                throw std::invalid_argument("Chain::product_mps: local vector of the wrong dimension");
            auto T = ITensor(s);
            for (auto k : range1(dim(s))) T.set(s=k,vecs[j-1][k-1]);
            site_vectors.push_back(T);
            }
        return build_product_state(site_vectors);
        }

    // The inverse of bindings.cc's mps_site_arrays(): an MPS on sites_
    // from dense site arrays, data[j-1] being site j's (left link, site,
    // right link) array flattened in row-major order with shape
    // shapes[j-1], length-1 links at the open ends. The elementwise
    // product of MPS (pyitensor/rsi.py) runs on arrays for every backend
    // and comes back through here. Fresh dense links, no orthogonality
    // centre assumed. Dense indices only: on sites_ without a sector, and
    // with dense=true on dense_sites_ also while a sector is set, the
    // storage of a state of another backend or session that is not in the
    // sector (mpsinterop.py).
    MPS
    mps_from_site_arrays(std::vector<std::vector<Cplx>> const& data,
                         std::vector<std::vector<int>> const& shapes,
                         bool dense=false) const
        {
        if (!dense) reject_sector("mps_from_site_arrays");
        auto const& S = dense ? dense_sites_ : sites_;
        int N = S.length();
        check_array_shapes(data,shapes,S,"mps_from_site_arrays");
        std::vector<Index> links;
        for (int k=1;k<N;k++)
            links.push_back(Index(shapes[k-1][2],TagSet("Link,l="+std::to_string(k))));
        MPS psi(N);
        for (int i=1;i<=N;i++)
            {
            auto s = S.si(i);
            std::vector<Index> inds;
            if (i>1) inds.push_back(links[i-2]);
            inds.push_back(s);
            if (i<N) inds.push_back(links[i-1]);
            auto T = ITensor(IndexSet(inds));
            int dl = shapes[i-1][0], ds = shapes[i-1][1], dr = shapes[i-1][2];
            auto const& v = data[i-1];
            for (int a=0;a<dl;a++)
            for (int b=0;b<ds;b++)
            for (int c=0;c<dr;c++)
                {
                Cplx x = v[((long)a*ds+b)*dr+c];
                std::vector<IndexVal> ivs;
                if (i>1) ivs.push_back(links[i-2]=a+1);
                ivs.push_back(s=b+1);
                if (i<N) ivs.push_back(links[i-1]=c+1);
                T.set(ivs,x);
                }
            psi.set(i,T);
            }
        // No gauge is known, so one sweep from the right end makes the
        // state right-canonical with its centre on site 1, dropping only
        // exactly-zero singular values (Cutoff 0), as the "python"
        // Chain.mps_from_site_arrays does.
        psi.leftLim(0);
        psi.rightLim(N+1);
        if (N>1) psi.position(1,{"Cutoff",0.0});
        return psi;
        }

    // A state of this chain's conserved sector from graded site arrays,
    // the v3 end of the import of a dense state into a sector
    // (mpsinterop.py, which grades it with pyitensor/grading.py). The
    // arrays are (left link, site, right link) as in mps_from_site_arrays,
    // and every bond state has a definite charge of the block left of the
    // bond. witness[j-1][c] = (a, b) names, for the state c of the bond
    // right of site j, a state a of the bond left of site j (0 for j=1)
    // and a basis state b of site j whose charges add up to the charge of
    // c; witness[N-1] has the one entry of the open right end, whose
    // charge is the total. So the QN of every bond state is computed here
    // from the site QNs, with ITensor's own arithmetic, and no quantum
    // number names cross the bridge. The links follow MPS::init_tensors
    // (mps.cc): the QN of a link state is the charge right of the bond,
    // the total minus its left charge, with arrow Out on the tensor left of
    // the bond and In on the one right of it, so the first tensor carries
    // the total as its flux and every other one carries zero. An element
    // whose charges do not give that flux must be an exact zero (a graded
    // array is zero outside its blocks), and a nonzero one throws rather
    // than reaching ITensor's aborting check. One sweep to site 1 with
    // Cutoff 0 refactors every link with ITensor's own SVD, so the state
    // has the arrows of every other state of the session, which MPS sums
    // rely on (plussers in mpsalgs.cc takes the arrow of one operand).
    MPS
    mps_from_graded_arrays(std::vector<std::vector<Cplx>> const& data,
                           std::vector<std::vector<int>> const& shapes,
                           std::vector<std::vector<std::pair<int,int>>> const& witness) const
        {
        if (!has_sector_)
            throw std::invalid_argument("Chain::mps_from_graded_arrays: no conserved "
                  "sector is set on this chain");
        int N = sites_.length();
        check_array_shapes(data,shapes,sites_,"mps_from_graded_arrays");
        if ((int)witness.size()!=N)
            throw std::invalid_argument("Chain::mps_from_graded_arrays: one list of "
                  "witnesses per site is needed");
        // left[j-1][c]: the charge of the block of sites 1..j for the
        // state c of the bond right of site j
        std::vector<std::vector<QN>> left(N);
        for (int j=1;j<=N;j++)
            {
            int dl = shapes[j-1][0], ds = shapes[j-1][1], dr = shapes[j-1][2];
            if ((int)witness[j-1].size()!=dr)
                throw std::invalid_argument(tinyformat::format("Chain::mps_from_graded_arrays: "
                      "site %d has %d bond states and %d witnesses",j,dr,
                      int(witness[j-1].size())));
            for (int c=0;c<dr;c++)
                {
                int a = witness[j-1][c].first, b = witness[j-1][c].second;
                if (a<0 || a>=dl || b<0 || b>=ds)
                    throw std::invalid_argument(tinyformat::format("Chain::mps_from_graded_arrays: "
                          "a witness of site %d is out of range",j));
                auto q = qn(sites_(j)=b+1);
                left[j-1].push_back(j>1 ? left[j-2][a]+q : q);
                }
            }
        auto total = left[N-1].at(0);
        // the links: the states of each bond grouped by their right charge,
        // in the order of first appearance, and the position of every state
        std::vector<Index> links;
        std::vector<std::vector<int>> where(N); // where[j-1][c]: 1-based value
        std::vector<std::vector<QN>> right(N);
        for (int j=1;j<N;j++)
            {
            int dr = shapes[j-1][2];
            std::vector<QN> blocks;
            std::vector<long> sizes;
            std::vector<int> block_of(dr), pos_in(dr);
            for (int c=0;c<dr;c++)
                {
                auto q = total-left[j-1][c];
                right[j-1].push_back(q);
                int k = -1;
                for (int m=0;m<(int)blocks.size();m++) if (blocks[m]==q) { k = m; break; }
                if (k<0) { blocks.push_back(q); sizes.push_back(0); k = int(blocks.size())-1; }
                block_of[c] = k;
                pos_in[c] = int(sizes[k]);
                sizes[k] += 1;
                }
            std::vector<long> offset(blocks.size(),0);
            for (size_t m=1;m<blocks.size();m++) offset[m] = offset[m-1]+sizes[m-1];
            for (int c=0;c<dr;c++) where[j-1].push_back(int(offset[block_of[c]]+pos_in[c]+1));
            Index::qnstorage qs;
            for (size_t m=0;m<blocks.size();m++) qs.emplace_back(blocks[m],sizes[m]);
            links.push_back(Index(std::move(qs),Out,TagSet("Link,l="+std::to_string(j))));
            }
        MPS psi(N);
        for (int i=1;i<=N;i++)
            {
            auto s = sites_.si(i);
            std::vector<Index> inds;
            if (i>1) inds.push_back(dag(links[i-2]));
            inds.push_back(s);
            if (i<N) inds.push_back(links[i-1]);
            auto T = ITensor(IndexSet(inds));
            auto flux_wanted = (i==1) ? total : QN();
            int dl = shapes[i-1][0], ds = shapes[i-1][1], dr = shapes[i-1][2];
            auto const& v = data[i-1];
            bool any = false;
            for (int a=0;a<dl;a++)
            for (int b=0;b<ds;b++)
            for (int c=0;c<dr;c++)
                {
                Cplx x = v[((long)a*ds+b)*dr+c];
                if (x==Cplx(0.0,0.0)) continue;
                auto f = qn(s=b+1);
                if (i>1) f = f-right[i-2][a];
                if (i<N) f = f+right[i-1][c];
                if (!(f==flux_wanted))
                    throw std::invalid_argument(tinyformat::format("Chain::mps_from_graded_arrays: "
                          "site %d has a nonzero element outside its charge blocks",i));
                std::vector<IndexVal> ivs;
                if (i>1) ivs.push_back(dag(links[i-2])=where[i-2][a]);
                ivs.push_back(s=b+1);
                if (i<N) ivs.push_back(links[i-1]=where[i-1][c]);
                T.set(ivs,x);
                any = true;
                }
            if (!any)
                throw std::invalid_argument(tinyformat::format("Chain::mps_from_graded_arrays: "
                      "the tensor of site %d is zero",i));
            psi.set(i,T);
            }
        check_sector_total(total,"mps_from_graded_arrays");
        psi.leftLim(0);
        psi.rightLim(N+1);
        if (N>1) psi.position(1,{"Cutoff",0.0});
        return psi;
        }

    // Where the site indices of a state are, for the import of a state
    // that may come from another session (mpsinterop.py): 0 when they are
    // this session's current sites_, 1 when they are its dense_sites_
    // while a sector is set (a promoted state), -1 otherwise (a state of
    // another session, another chain, or another sector setting).
    int
    mps_site_set(MPS const& wf) const
        {
        int N = sites_.length();
        if (length(wf)!=N) return -1;
        bool cur = true, den = has_sector_;
        for (int j=1;j<=N && (cur || den);++j)
            {
            if (cur) cur = hasIndex(wf(j),sites_(j));
            if (den) den = hasIndex(wf(j),dense_sites_(j));
            }
        if (cur) return 0;
        if (den) return 1;
        return -1;
        }

    // A state of this chain's sector held by another session (its QN site
    // indices have other ids), put on this session's sector sites with
    // nothing else changed: no sweep, no cut and its norm kept, unlike
    // rebase_sector_mps. Throws std::invalid_argument when the site
    // indices do not carry the blocks of this chain's sector sites, and
    // std::runtime_error when the state is in another sector of the same
    // quantum numbers (its total QN), which the Python side reads as "go
    // dense".
    MPS
    relabel_sector_mps(MPS const& wf) const
        {
        if (!has_sector_)
            throw std::invalid_argument("Chain::relabel_sector_mps: no conserved "
                  "sector is set on this chain");
        int N = sites_.length();
        if (length(wf)!=N)
            throw std::invalid_argument(tinyformat::format("Chain::relabel_sector_mps: "
                  "a state of %d sites on a chain of %d",length(wf),N));
        std::vector<Index> v;
        v.reserve(N);
        for (int j=1;j<=N;++j)
            {
            auto s = siteIndex(wf,j);
            auto t = sites_(j);
            if (!same_qn_blocks(s,t))
                throw std::invalid_argument(tinyformat::format("Chain::relabel_sector_mps: "
                      "the site %d of the state does not carry the quantum numbers "
                      "of the sector sites of this chain",j));
            v.push_back(t);
            }
        auto out = replaceSiteInds(wf,IndexSet(std::move(v)));
        check_sector(out,"relabel_sector_mps");
        return out;
        }

    // |1>> = prod_i sum_a |a>_{2i-1}|a>_{2i} on a doubled chain (ket and
    // bra sites alternating), bond dimension d inside each pair and 1
    // between pairs, not normalized (pyitensor/vectorize.py's
    // identity_mps).
    MPS
    doubled_identity_mps() const
        {
        return pair_charge_identity(-1);
        }

    // |1_q>>, the identity of the sector of total charge q, the charge of
    // a local basis state being its index (vectorize.py's
    // sector_identity_mps): a charge counter of dimension q+1 rides on the
    // bonds between pairs.
    MPS
    sector_identity_mps(int q) const
        {
        if (q<0) throw std::invalid_argument("Chain::sector_identity_mps: the charge must be >= 0");
        return pair_charge_identity(q);
        }

    void
    set_sweep_params(int maxm, int nsweeps, double cutoff, double noise)
        {
        maxm_ = maxm;
        nsweeps_ = nsweeps;
        cutoff_ = cutoff;
        noise_ = noise;
        }

    void
    set_mpomaxm(int mpomaxm) { mpomaxm_ = mpomaxm; }

    // How the recursions that add MPO-MPS products truncate them, the
    // counterpart of pyitensor/chain.py's Chain.set_compress_method():
    // "deterministic" (density matrices in KPM and NH-KPM, exact products
    // in BiCGSTAB), "sketch" (sketch.h) or "auto" (the sketch).
    // In a conserved sector the sums of states take qnsketch.h, and the
    // products of MPOs, the subspace expansion and the norms of CLIK-MPS
    // stay deterministic.
    void
    set_compress_method(std::string const& method)
        {
        if (method!="auto" && method!="deterministic" && method!="sketch")
            throw std::invalid_argument("Chain::set_compress_method: unknown method '"
                    +method+"' (have: auto, deterministic, sketch)");
        compress_method_ = method;
        }

    // One stream of random draws for the sketched operations of one public
    // call, the counterpart of pyitensor/chain.py's begin_sketch_stream
    // (sketchstream.py). Until the matching end_sketch_stream(), apply_mpo,
    // sum_mps_weighted, mult_mpo and the companions of
    // global_subspace_expand draw from sketch_stream_, seeded with 0 here;
    // outside a stream each draws from a generator of seed 0 of its own,
    // so that one call repeats. A stream inside another keeps the outer
    // one, and an end with no open stream does nothing. The norms that
    // certify an answer (combination_norm(s), residual_with) and the
    // recursions with a generator of their own (KPM, NH-KPM,
    // bicstab_sketch) do not read it. One draw reused at every step of a
    // recursion correlates the error of the sketch where maxm cuts: the
    // Taylor anneal of Thermal_Spin_Chain on 10 spins (maxm 24, T=0.05)
    // ended 1.45 times further from ED than the density matrices (2026-12-18b
    // hole hunt). The loops in C++ open it with SketchStream.
    void
    begin_sketch_stream() const
        {
        if (sketch_depth_++==0) sketch_stream_.seed(0);
        }

    void
    end_sketch_stream() const
        {
        if (sketch_depth_>0) --sketch_depth_;
        }

    // Ground-state bond-dimension ramp (see make_sweeps_ramped()). Kept
    // as its own setter rather than widening set_sweep_params(), which
    // has ~15 call sites across vev/kpm/excited/nhdmrg on the Python side
    // and in both bindings.cc files. enabled=false reproduces the
    // original flat-maxdim schedule exactly.
    void
    set_bond_ramp(bool enabled, int start, double fraction, double noise_decay)
        {
        ramp_ = enabled;
        ramp_start_ = start;
        ramp_fraction_ = fraction;
        ramp_noise_decay_ = noise_decay;
        }

    // The ground-state solver of gs_energy(): "TWO_SITE" (ITensor's two-site
    // dmrg(), the default) or "CBE" (cbe.h's dmrg_cbe, one-site DMRG with
    // controlled bond expansion), the counterpart of pyitensor/chain.py's
    // Chain.set_dmrg_method(). cbe_delta, the expansion fraction, is also
    // read by the CBE-TDVP methods. Only gs_energy() reads the method.
    void
    set_dmrg_method(std::string const& method, double cbe_delta)
        {
        if (method!="TWO_SITE" && method!="CBE")
            throw std::invalid_argument("Chain::set_dmrg_method: unknown method '"
                    +method+"', expected 'TWO_SITE' or 'CBE'");
        if (!(cbe_delta>=0))
            throw std::invalid_argument("Chain::set_dmrg_method: cbe_delta must be >= 0");
        dmrg_method_ = method;
        cbe_delta_ = cbe_delta;
        }

    void
    set_verbose(bool verbose) { verbose_ = verbose; }

    // -- conserved sector: opt-in quantum-number conservation ----------
    //
    // `qns` is a list of (quantum-number name, target value) pairs -- e.g.
    // {{"Nf",6}} for "the ground state at exactly 6 particles", {{"Sz",0}}
    // for the total-Sz=0 sector (ITensor's own integer 2*Sz units, so a
    // value of 1 means one spin-1/2's worth), {{"Nf",6},{"Sz",0}} on a
    // Hubbard chain. An empty list turns sector mode back off, restoring
    // this session's default dense behavior exactly.
    //
    // This rebuilds sites_ with QN-carrying indices (get_sites.h's
    // SpinX(site_types,conserved)), which makes every MPS and MPO
    // previously built against this session's old Index objects
    // meaningless -- so the Hamiltonian, the stored ground state and every
    // cached band edge/iDMRG/VUMPS snapshot are dropped here, exactly as
    // if the chain had just been constructed. Python re-sends the
    // Hamiltonian on the next gs_energy() because the sector is part of
    // groundstate.py's send-cache key.
    //
    // Two consequences, both enforced rather than left to be discovered:
    // every operator built on a sector-mode chain must itself conserve the
    // sector's quantum numbers (sector_terms() rejects the ones that
    // don't, naming them, instead of letting ITensor abort the process),
    // and DMRG starts from a sum of random in-sector product states rather
    // than randomMPS -- this ITensor has no randomMPS(InitState,m>1) at
    // all (mps.cc's own Error), and randomMPS(SiteSet) refuses to guess a
    // sector.
    //
    // `spins` gives spinless fermion modes a spin (empty, or one label per
    // site: +1 up, -1 down, 0 none), so that a chain which stores spinful
    // electrons on them can hold an Sz sector (get_sites.h's
    // labelled_fermion_site()). The type codes and the dense sites do not
    // change.
    void
    set_conserved_sector(std::vector<std::pair<std::string,int>> const& qns,
                         std::vector<int> const& spins = {})
        {
        if (!spins.empty())
            {
            if (spins.size()!=site_types_.size())
                throw std::invalid_argument(tinyformat::format("Chain::set_conserved_sector: "
                      "%d spin labels for %d sites",int(spins.size()),int(site_types_.size())));
            for (size_t k=0;k<spins.size();++k)
                if (std::abs(spins[k])>1 || (spins[k]!=0 && site_types_[k]!=0))
                    throw std::invalid_argument(tinyformat::format("Chain::set_conserved_sector: "
                          "a spin label is +1 or -1 and belongs to a spinless fermion mode, "
                          "got %d on site %d of type code %d",spins[k],int(k+1),site_types_[k]));
            }
        std::set<std::string> names;
        for (auto const& q : qns)
            {
            if (q.first!="Nf" && q.first!="Sz" && q.first!="Nb" && !is_named_charge(q.first))
                throw std::invalid_argument(tinyformat::format("Chain::set_conserved_sector: unknown quantum "
                      "number \"%s\" (known: Nf, Sz, Nb, Pf, T, Ps, Pb, Nexc)",q.first));
            if (!names.insert(q.first).second)
                throw std::invalid_argument(tinyformat::format("Chain::set_conserved_sector: quantum number "
                      "\"%s\" given twice",q.first));
            }
        if (names.empty()) // sector mode off: back to plain dense sites
            {
            // dense_sites_, not a freshly minted SpinX(site_types_): it is
            // this chain's own original site set, so clearing the sector
            // restores exactly the indices the chain had before it was set
            // (and promote_to_dense() below can rebase a state onto them).
            sites_ = dense_sites_;
            sector_.clear();
            sector_spins_.clear();
            has_sector_ = false;
            forget_everything_built_on_sites();
            return;
            }
        if (names.count("Pf") && names.count("Nf"))
            throw std::invalid_argument("Chain::set_conserved_sector: Nf fixes the "
                  "fermion parity Pf, so give Nf alone");
        if (names.count("Pb") || names.count("Nexc"))
            {
            bool boson = false;
            for (int t : site_types_) if (t>100) boson = true;
            if (!boson)
                throw std::invalid_argument("Chain::set_conserved_sector: Nexc and its "
                      "parity Pb need a chain with bosons");
            }
        if (names.size()>4)
            throw std::invalid_argument("Chain::set_conserved_sector: a sector holds at "
                  "most four quantum numbers here");
        // Every site must conserve something: ITensor has no SiteSet
        // mixing QN-carrying and dense indices, so a request that would
        // leave some site dense is rejected here rather than failing deep
        // inside a contraction later. A spin or boson site is the
        // exception: next to sites that carry the charge it takes one
        // block of charge zero (get_sites.h, neutral_index).
        std::set<std::string> offered;
        for (size_t k=0;k<site_types_.size();++k)
            {
            int spin = spins.empty() ? 0 : spins[k];
            auto own = site_qn_names(site_types_.at(k),spin);
            for (auto const& nm : site_named_charges(site_types_.at(k),spin)) own.push_back(nm);
            bool any = false;
            for (auto const& nm : own) if (names.count(nm)) { any = true; offered.insert(nm); }
            if (!any && !can_be_neutral(site_types_.at(k)))
                throw std::invalid_argument(tinyformat::format("Chain::set_conserved_sector: site %d (type code "
                      "%d) conserves none of the requested quantum numbers; it offers %s",
                      int(k+1),site_types_.at(k),
                      own.empty() ? std::string("none at all (no sector support for this "
                                                "site type)") : join_strings(own)));
            }
        for (auto const& nm : names)
            if (!offered.count(nm))
                throw std::invalid_argument(tinyformat::format("Chain::set_conserved_sector: no site in this "
                      "chain carries a quantum number named \"%s\"",nm));
        for (auto const& q : qns)
            {
            int m = modulus_of(q.first);
            if (m>0 && (q.second<0 || q.second>=m))
                throw std::invalid_argument(tinyformat::format("Chain::set_conserved_sector: %s "
                      "is defined modulo %d, so its value is 0 to %d, got %d",
                      q.first,m,m-1,q.second));
            }
        // Switch, then check the target is actually reachable -- and roll
        // back if it is not, so a rejected request leaves the chain exactly
        // as it was rather than half-switched into a sector whose every
        // later call would fail. (The check needs the new sites_/sector_ in
        // place, hence the try/catch rather than a pre-check.)
        auto old_sites = sites_;
        auto old_sector = sector_;
        auto old_spins = sector_spins_;
        bool old_has = has_sector_;
        sites_ = SpinX(site_types_,names,spins);
        sector_spins_ = spins;
        sector_ = qns;
        has_sector_ = true;
        try { sector_state_plan(); }
        catch (...)
            {
            sites_ = old_sites;
            sector_ = old_sector;
            sector_spins_ = old_spins;
            has_sector_ = old_has;
            throw; // nothing was invalidated, so the old H/wf0 stay valid
            }
        forget_everything_built_on_sites();
        }

    // The currently requested sector, empty when sector mode is off.
    std::vector<std::pair<std::string,int>>
    conserved_sector() const { return sector_; }

    // Leave sector mode *keeping* the state that was computed inside the
    // sector -- the one thing set_conserved_sector() with no quantum
    // numbers cannot do, since it drops everything built on the old sites.
    //
    // The point is the operations a sector forbids. While a sector is set,
    // sector_terms() rejects any operator that does not conserve it (a bare
    // C on an Nf-fixed chain, Sx on an Sz-fixed one, a pairing or transverse
    // field), and it has to: AutoMPO aborts the whole process over a
    // flux-violating term rather than raising anything catchable. After
    // promoting, the very same wavefunction lives on ordinary dense sites
    // and every one of those operators is legal again -- so the natural
    // workflow "solve for the ground state at exactly N particles, then
    // apply c_i to it / quench it with a pairing term / take a dynamical
    // correlator of C" works, with the sector used for the part that
    // benefits from it and dropped for the part that cannot tolerate it.
    //
    // The conversion is exact, not an approximation or a re-solve: a
    // QN-conserving MPS is the same wavefunction as its dense counterpart,
    // stored block-sparsely. ITensor's own removeQNs() (mps.cc) scatters
    // every block back into a full dense tensor and strips the QN store
    // from each index, and replaceSiteInds() rebases the physical legs onto
    // dense_sites_ -- the indices every operator built afterwards carries.
    // Nothing is truncated and no number changes; only the storage does,
    // together with the block-sparsity speedup, which is gone from here on.
    //
    // What does NOT survive: the Hamiltonian MPO and the band-edge/iDMRG/
    // VUMPS caches, all of which were built against the QN indices. Python
    // re-sends the Hamiltonian on the next gs_energy() anyway, because the
    // sector is part of groundstate.py's send-cache key.
    void
    promote_to_dense()
        {
        if (!has_sector_) return; // already dense: nothing to promote
        MPS promoted;
        bool had_wf0 = have_wf0_;
        if (had_wf0) promoted = to_dense_mps(wf0_);
        double energy = wf0_energy_;
        bool had_energy = have_wf0_energy_;
        sites_ = dense_sites_;
        sector_.clear();
        sector_spins_.clear();
        has_sector_ = false;
        forget_everything_built_on_sites();
        if (had_wf0) { wf0_ = promoted; have_wf0_ = true; }
        wf0_energy_ = energy;
        have_wf0_energy_ = had_energy;
        }

    // The same conversion applied to one MPS handle Python is already
    // holding (a gs_wavefunction() result, an apply_operator() output, an
    // excited state): those carry whichever site indices were current when
    // they were produced, so promoting the session alone would leave them
    // on stale QN indices and any later contraction against a freshly built
    // operator would not find a matching index. Safe to call on an already
    // dense MPS too -- removeQNs() returns it untouched and
    // replaceSiteInds() is a no-op once the indices already match.
    MPS
    promote_mps(MPS const& wf) const { return to_dense_mps(wf); }

    // A state of this chain's conserved sector solved on another session
    // (a copy of the chain, whose QN site indices are its own), put on
    // this session's sector sites and cut to at most maxdim states per
    // bond; maxdim <= 0 cuts nothing. Both site sets come from the same
    // site types and quantum numbers, so their indices have the same
    // blocks and differ only by their ids: replaceSiteInds() relabels
    // them exactly, and the links keep their QN blocks. The cut is an SVD
    // sweep: the state is brought to its last site with nothing cut, then
    // back to site 1 keeping the largest maxdim singular values of every
    // bond (the QN svd merges the blocks), and normalized. The warm start
    // of the half head of nrgclustermps (_half_state); pyitensor/chain.py's
    // Chain.rebase_sector_mps is the same on "python".
    MPS
    rebase_sector_mps(MPS const& wf, int maxdim) const
        {
        if (!has_sector_)
            throw std::invalid_argument("Chain::rebase_sector_mps: no conserved "
                  "sector is set on this chain");
        int N = sites_.length();
        if (length(wf)!=N)
            throw std::invalid_argument(tinyformat::format("Chain::rebase_sector_mps: "
                  "a state of %d sites on a chain of %d",length(wf),N));
        std::vector<Index> v;
        v.reserve(N);
        for (int j=1;j<=N;++j)
            {
            auto s = siteIndex(wf,j);
            auto t = sites_(j);
            bool same = hasQNs(s) && dim(s)==dim(t) && dir(s)==dir(t)
                        && nblock(s)==nblock(t);
            for (long b=1; same && b<=nblock(s); ++b)
                same = (qn(s,b)==qn(t,b)) && blocksize(s,b)==blocksize(t,b);
            if (!same)
                throw std::invalid_argument(tinyformat::format("Chain::rebase_sector_mps: "
                      "the site %d of the state does not carry the quantum numbers "
                      "of the sector sites of this chain (a dense state, or a state "
                      "of other site types or quantum numbers)",j));
            v.push_back(t);
            }
        if (state_vanishes(wf))
            throw std::invalid_argument("Chain::rebase_sector_mps: the state is zero");
        auto out = replaceSiteInds(wf,IndexSet(std::move(v)));
        check_sector(out,"rebase_sector_mps");
        out.position(N,{"Cutoff",0.0});
        if (maxdim>0) out.position(1,{"Cutoff",0.0,"MaxDim",maxdim});
        else out.position(1,{"Cutoff",0.0});
        out.normalize();
        return out;
        }

    // The solver's scale is the one the MPO was built at, reported by
    // to_mpo_unit() from the merged AutoMPO, so the two readings cannot
    // part: taken from the raw term list, a list whose duplicate strings
    // cancel (s*H + Sz0 - Sz0, exactly s*H) got a unit-scaled MPO and an
    // unscaled solve, 0.12 to 0.52 off at s=1e-10 (2026-09-25b audit,
    // finding 28).
    void
    set_hamiltonian(std::vector<MOTerm> const& terms)
        {
        double up = 1.0;
        auto H = mpo_from_terms(terms,&up);
        set_hamiltonian_mpo(H);
        hscale_up_ = up; // after: the MPO route resets all three
        set_hamiltonian_scales(terms);
        }

    // The scales of H that the solvers read, from its terms. An MPO does not
    // hold them: set_hamiltonian_mpo() leaves them unknown, and this gives
    // them for one whose terms are known.
    void
    set_hamiltonian_scales(std::vector<MOTerm> const& terms)
        {
        hunit_ = 0.0;
        hmoving_ = hdiagonal_ = 0.0;
        for (auto const& t : terms)
            {
            bool constant = true, diagonal = true;
            for (auto const& f : t.factors)
                {
                constant = constant && f.name=="Id";
                diagonal = diagonal && is_diagonal_name(f.name);
                }
            if (!constant) hunit_ = std::max(hunit_,std::abs(t.coef));
            if (!diagonal) hmoving_ += std::abs(t.coef);
            else if (!constant) hdiagonal_ += std::abs(t.coef);
            }
        if (hunit_==0.0) hunit_ = 1.0; // H is a constant
        h_skips_a_site_ = terms_skip_a_site(terms);
        }

    // Set the Hamiltonian from an ALREADY-BUILT MPO, bypassing the symbolic
    // term list entirely -- the counterpart of set_hamiltonian(terms) for an
    // operator that was assembled with MPO algebra (build_operator +
    // multiply_operators/sum_operators/scale_operator, i.e. Python's
    // toMPO()/StaticOperator).
    //
    // Why this exists: some operators are cheap as an MPO and expensive as a
    // term list. The standing example is a total-spin penalty
    // g*S^2_total = g*((sum_i Sx_i)^2 + (sum_i Sy_i)^2 + (sum_i Sz_i)^2),
    // used to project onto a spin sector in a ground-state-only solver. As
    // symbols it is O(n^2) terms (measured: 2030 terms at 12 orbitals against
    // 302 for the Hamiltonian itself); as MPOs it is three squares of
    // extensive one-body operators, each of small bond dimension, so building
    // it as (Sx*Sx + Sy*Sy + Sz*Sz) is exact and stays compact regardless of
    // system size.
    //
    // Note this is a convenience-and-structure route, not automatically a
    // speed one: ITensor's own toMPO already SVD-compresses the term list,
    // and on that same measurement 6.7x the terms cost only 1.4x the sweep
    // time, so the term-count blow-up largely does NOT propagate into the
    // solve. What this buys is the ability to express an operator the way it
    // is naturally structured, and to avoid materializing a term list that
    // grows quadratically when the operator itself does not.
    //
    // An already-built MPO carries no term list to read a scale from, so
    // the local eigensolver sees it as given (hscale_up_ = 1): a Hamiltonian
    // assembled this way in units where its coefficients are well below 1
    // still meets davidson()'s absolute 1E-10 (see solver_hamiltonian()),
    // while the pieces it was built from are unit-scaled by build_mpo().
    //
    // An MPO on other site indices (of another chain, of the chain this one
    // is a copy of, of another conserved sector) is refused here: the next
    // solve would abort the process inside ITensor.
    void
    set_hamiltonian_mpo(MPO const& H)
        {
        bool same = (length(H)==sites_.length());
        for (int j=1; same && j<=length(H); ++j)
            same = hasIndex(H(j),sites_(j)) && hasIndex(H(j),prime(sites_(j)));
        if (!same)
            throw std::invalid_argument("Chain::set_hamiltonian_mpo: this "
                "operator belongs to a different site set than the chain "
                "currently has (an operator of another chain, of the chain "
                "this one is a copy of, or of another conserved-sector "
                "setting). Build it again on this chain with toMPO().");
        H_ = H;
        hscale_up_ = 1.0;
        hunit_ = 0.0; // no terms to read it from
        hmoving_ = hdiagonal_ = 0.0;
        h_skips_a_site_ = true; // no term list to read it from
        have_H_ = true;
        have_wf0_energy_ = false; // any cached energy is now stale
        have_bandwidth_min_ = false; // ...and so is any cached bandwidth
        have_bandwidth_max_ = false;
        }

    // Whether the diagonal terms of H are far larger than those that move
    // something (groundstate.py's is_stiff), such as a charge penalty
    bool
    has_large_terms() const { return hmoving_>0.0 && hdiagonal_>10*hmoving_; }

    double
    gs_energy(bool skip_dmrg=false)
        {
        if (!have_H_) throw std::runtime_error("Chain::gs_energy called before set_hamiltonian");
        if (skip_dmrg && have_wf0_ && have_wf0_energy_) return wf0_energy_;
        // A warm start (an MPS handed in by set_wavefunction, or simply
        // the previous gs_energy() call's own solution) must not be
        // truncated by the ramp's early low-maxdim sweeps -- pass its
        // bond dimension as the ramp floor. A fresh start has no such
        // constraint, and is built directly at the ramp's starting bond
        // dimension rather than at the full maxm_ only to be truncated
        // on the first sweep.
        //
        // A fresh start in a conserved sector is the exception: it runs at
        // the full maxm_ from the first sweep, as excited_states() always
        // did. No local solve leaves a charge that H conserves and the
        // sector does not fix (the S^z of a Hubbard chain at fixed Nf, the
        // S^z split of two uncoupled halves, the charge of an impurity
        // site), and ITensor's noise term is built from H, so it keeps
        // them too. The start of sector_mps() holds every value of such a
        // charge, and the first sweeps at the ramp's low bond dimension
        // decide which one survives from environments that represent
        // each value badly. Measured on the uncoupled surrogate dimer of
        // test_ysr_parity.py at 2Sz=0 (maxm=64): with the ramp the solve
        // stopped in a wrong S^z split, 3.4e-3 or 0.235 above ED with no
        // warning, in 5 of 8 starts; at full maxm_ in 0 of 18.
        int floor_dim = 0;
        if (have_wf0_) floor_dim = maxLinkDim(wf0_);
        else if (has_sector_) floor_dim = maxm_;
        auto sweeps = make_sweeps_ramped(nsweeps_,maxm_,floor_dim);
        bool fresh = !have_wf0_;
        if (fresh) open_spin_charges(sweeps);
        if (!have_wf0_)
            {
            if (dmrg_method_=="CBE") reject_sector("dmrg_method='CBE'"); // cbe.h is dense-only
            wf0_ = fresh_start(sweeps.maxdim(1));
            have_wf0_ = true;
            }
        double energy = 0;
        have_wf0_energy_ = false; // wf0_ is swept in place from here on
        try {
        if (dmrg_method_=="CBE")
            {
            reject_sector("dmrg_method='CBE'"); // cbe.h is dense-only
            // the same schedule as two-site dmrg(), with the noise mixed
            // into the Davidson start of the first sweep of a fresh start
            // only, as pyitensor/cbe.py's dmrg_cbe does
            std::vector<cbe::SweepParams> sp;
            for (int sw=1;sw<=sweeps.nsweep();sw++)
                sp.push_back({sweeps.maxdim(sw),sweeps.cutoff(sw),
                              (fresh && sw==1) ? sweeps.noise(1) : 0.0,
                              dmrg_niter_,!(fresh && sw==1),has_large_terms()});
            announce_solver_scale();
            std::vector<std::vector<double>> rows;
            energy = cbe::dmrg_cbe(wf0_,solver_hamiltonian(H_),sp,cbe_delta_,
                                   true,!verbose_,&rows)/hscale_up_;
            for (auto& r : rows)
                for (int k=0;k<3;k++) r[k] /= hscale_up_; // energies, see solver_hamiltonian()
            gs_record = rows;
            }
        else
            {
            // the observer records the sweeps for gs_sweep_record(), and
            // prints what ITensor's default one prints
            SweepRecorder obs(wf0_,dmrg_args());
            auto args = dmrg_args();
            args.add("PreconditionFrom",fresh ? 2 : 1);
            args.add("Turn",has_large_terms());
            energy = fastlocal::dmrg(wf0_,solver_hamiltonian(H_),sweeps,obs,args)/hscale_up_;
            for (auto& r : obs.record)
                for (int k=0;k<3;k++) r[k] /= hscale_up_; // energies, see solver_hamiltonian()
            gs_record = obs.record;
            }
        }
        catch (...)
            {
            have_wf0_ = false; // half swept, not a start for the next solve
            throw;
            }
        check_sector(wf0_,"gs_energy"); // no-op unless sector mode is on
        wf0_energy_ = energy;
        have_wf0_energy_ = true;
        return energy;
        }

    // The sweep record of the solve that produced the state held, one row
    // per sweep: {energy after the sweep, lowest and highest local
    // eigenvalue of the sweep, largest truncation error, maxdim}, the
    // energies in the units of H. Empty when the state held is not a
    // solve's own (have_wf0_energy_ false: a state set with
    // set_wavefunction(), or none). A CBE solve keeps the same rows. Read by
    // groundstate.py's check_gs_convergence; the same record as
    // pyitensor's Chain.gs_sweep_record().
    std::vector<std::vector<double>>
    gs_sweep_record() const
        {
        if (!have_wf0_ || !have_wf0_energy_) return {};
        return gs_record;
        }

    // ITensor's DMRGObserver, which also keeps the sweep record above. It
    // calls the base measure(), so a verbose solve prints as before.
    class SweepRecorder : public DMRGObserver
        {
        public:
        std::vector<std::vector<double>> record;
        SweepRecorder(MPS const& psi, Args const& args) : DMRGObserver(psi,args) { }
        void
        measure(Args const& args) override
            {
            DMRGObserver::measure(args);
            int sw = args.getInt("Sweep",0);
            double e = args.getReal("Energy",0);
            double te = args.getReal("Truncerr",0);
            if ((int)record.size() < sw)
                record.push_back({e,e,e,te,(double)args.getInt("MaxDim",0)});
            auto& r = record.back();
            r[0] = e;
            r[1] = std::min(r[1],e);
            r[2] = std::max(r[2],e);
            r[3] = std::max(r[3],te);
            }
        };
    std::vector<std::vector<double>> gs_record;

    // Ends the sweeps of an excited state once two of them in a row change no
    // local energy by more than tol, the rule of dmrg.py's _PenalizedSchedule.
    // change is that of the last sweep, -1 after a single one.
    class QuietStop : public DMRGObserver
        {
        std::vector<double> now, before;
        int quiet = 0;
        double tol;
        public:
        double change = -1;
        QuietStop(MPS const& psi, Args const& args, double t) : DMRGObserver(psi,args), tol(t) { }
        void
        measure(Args const& args) override
            {
            DMRGObserver::measure(args);
            now.push_back(args.getReal("Energy",0));
            }
        bool
        checkDone(Args const&) override
            {
            if (now.size()==before.size())
                {
                change = 0;
                for (size_t i=0;i<now.size();i++)
                    change = std::max(change,std::abs(now[i]-before[i]));
                }
            quiet = (change>=0 && change<=tol) ? quiet+1 : 0;
            before.swap(now);
            now.clear();
            return quiet>=2;
            }
        };

    MPS const&
    gs_wavefunction() const
        {
        if (!have_wf0_) throw std::runtime_error("Chain::gs_wavefunction called before gs_energy");
        return wf0_;
        }

    void
    set_wavefunction(MPS const& wf)
        {
        // An MPS built while a different sector setting was in force is
        // not merely in the wrong sector, its indices belong to a
        // different SiteSet entirely -- catch both here rather than in
        // the middle of a contraction.
        if (has_sector_ != hasQNs(wf(1)))
            throw std::invalid_argument("Chain::set_wavefunction: this wavefunction was built with a different "
                  "conserved-sector setting than the chain currently has");
        require_sites(wf,"set_wavefunction");
        check_sector(wf,"set_wavefunction");
        wf0_ = wf;
        have_wf0_ = true;
        have_wf0_energy_ = false; // energy no longer matches wf0_
        }

    // Drop the warm start, so that the next gs_energy() solves from a fresh
    // random MPS (Many_Body_Chain.restart()). Without it a chain reused
    // across set_hamiltonian() swept the previous Hamiltonian's state, and
    // when every term conserves total Sz a two-site sweep cannot leave the
    // sector of that state: a field sweep stayed in an old Sz sector.
    void
    clear_wavefunction()
        {
        have_wf0_ = false;
        have_wf0_energy_ = false;
        }

    // Generalized-eigenvalue DMRG: solves H|psi>=lambda*A|psi> for a
    // Hermitian positive-definite metric operator A (A=identity reduces
    // this exactly to plain gs_energy()) via a self-consistent Lagrange-
    // multiplier iteration -- a line-for-line port of pyitensor/dmrg.py's
    // dmrg_generalized() against ITensor v3's own dmrg()/Sweeps/sum()
    // instead of the hand-rolled two-site sweep pyitensor uses (see that
    // function's own docstring for the full derivation). Minimizing
    // <psi|H|psi> subject to the metric normalization <psi|A|psi>=1 has
    // stationarity condition (H-lambda*A)|psi>=mu|psi> for Lagrange
    // multiplier lambda -- the *ordinary* (plain-normalized) eigenproblem
    // of the shifted operator H-lambda*A, exactly what a standard DMRG
    // sweep already finds; at mu=0 this is precisely H|psi>=lambda*A|psi>.
    // Each outer iteration therefore (i) builds the MPO H-lambda*A from
    // the current lambda estimate, (ii) runs *one* ordinary DMRG sweep
    // against it (a length-1 Sweeps object, reusing wf0_ as the warm
    // start every iteration -- ITensor's own dmrg() always starts from
    // whatever MPS it's handed, exactly like gs_energy()'s own re-use of
    // wf0_ across calls), then (iii) updates lambda to the freshly-swept
    // state's generalized Rayleigh quotient <psi|H|psi>/<psi|A|psi>. One
    // outer iteration per nsweeps_, with noise halved off partway through
    // exactly like nhdmrg()'s own per-sweep loop above (this can't just
    // hand the whole make_sweeps() schedule to one dmrg() call the way
    // gs_energy() does, since lambda must be updated between sweeps).
    // H-lambda*A is rebuilt from the *original* H_, A each outer
    // iteration (never accumulated), so its own bond dimension never
    // grows across outer iterations -- always at most
    // bondDim(H_)+bondDim(A), summed by sum_mpo(), which truncates once at
    // cutoff_ and keeps a small difference of two large operators (H with a
    // constant, which lambda*A cancels). Measured
    // directly: forcing an exact (Cutoff=0) sum here instead -- closer
    // to pyitensor/dmrg.py's own mps_sum(H,A*(-lam)), which does default
    // to a lossless sum -- costs a *lot* more than it buys: on an 8-site
    // benchmark case this made every outer sweep run against a
    // meaningfully higher-bond-dimension Heff (AutoMPO's own term-built
    // H_ is not bond-dimension-minimal, so cutoff_'s ordinary truncation
    // is doing real compression here, not just absorbing floating-point
    // noise) for a ~30x slowdown (0.13s -> 4.2s) and *no* accuracy
    // improvement (the exact-sum run's error against the ED ground truth
    // was not smaller). cutoff_ defaults tiny (1e-12) and mpomaxm_ large,
    // so this convention already agrees with pyitensor to near machine
    // precision in practice -- see
    // examples/groundstate/dmrg_generalized_benchmark. lam0 (optional,
    // NaN meaning "unset"): starting lambda estimate; NaN (the default)
    // instead seeds it from wf0_'s own current generalized Rayleigh
    // quotient.
    //
    // H_ is assumed Hermitian (checked by groundstate.py's Python-level
    // wrapper before this is ever called, not here); A is assumed
    // Hermitian positive definite (not checked at all, same
    // documented-but-unenforced precondition arpacktk.py's
    // mpsiram_generalized has for its own M).
    // ITensor v3's dmrg() aborts the whole process (SIGABRT, "LocalOp is
    // default constructed") rather than raising a catchable exception
    // for chains with fewer than 3 sites (see mode.py's own get_mode(),
    // which exists specifically to route gs_energy()/every other DMRG
    // entry point around this by falling back to ED) -- there is no ED
    // fallback for this method, so that case is rejected explicitly
    // below instead of silently crashing the interpreter.
    double
    gs_energy_generalized(std::vector<MOTerm> const& terms_a,
                           double lam0=std::numeric_limits<double>::quiet_NaN())
        {
        if (!have_H_) throw std::runtime_error("Chain::gs_energy_generalized called before set_hamiltonian");
        if (sites_.length()<3)
            throw std::runtime_error("Chain::gs_energy_generalized: ITensor v3's two-site dmrg() "
                  "aborts the whole process for chains shorter than 3 sites "
                  "(see mode.py's own itensor_version==3 guard) -- use "
                  "itensor_version=\"python\" for short chains instead");
        auto A = mpo_from_terms(terms_a);
        bool fresh = !have_wf0_;
        if (!have_wf0_)
            {
            wf0_ = fresh_start(maxm_);
            have_wf0_ = true;
            }
        double lam = lam0;
        if (std::isnan(lam))
            {
            double a0 = innerC(wf0_,A,wf0_).real();
            double h0 = innerC(wf0_,H_,wf0_).real();
            lam = (std::abs(a0)>1e-14) ? h0/a0 : 0.0;
            }
        have_wf0_energy_ = false; // stale: the sweeps below change wf0_
        for (int sw=1;sw<=nsweeps_;++sw)
            {
            auto Heff = sum_mpo(H_,(-lam)*A);
            auto sweeps1 = Sweeps(1);
            sweeps1.maxdim() = maxm_;
            sweeps1.cutoff() = cutoff_;
            sweeps1.noise() = (sw<=nsweeps_/2) ? noise_ : 0.0;
            sweeps1.niter() = dmrg_niter_; // see dmrg_niter_
            // lam is read back from innerC below, so only the state of
            // this solve is used and the unit scale needs no undoing
            auto args = dmrg_args();
            args.add("PreconditionFrom",(fresh && sw==1) ? 0 : 1);
            args.add("Turn",has_large_terms());
            fastlocal::dmrg(wf0_,solver_hamiltonian(Heff),sweeps1,args);
            double a_psi = innerC(wf0_,A,wf0_).real();
            // positive, not only nonzero: A=-1 returned the largest
            // eigenvalue and an indefinite A a number that is no eigenvalue
            if (!(a_psi>1e-14))
                // "!(>tol)", not "<tol": a NaN a_psi fails *both*
                // comparisons, so the more obvious "<tol" form would let
                // a NaN silently slip past this guard -- found via code
                // review, same fix applied to pyitensor/dmrg.py's
                // identical guard.
                // a throw, not ITensor's Error(), which calls abort() and
                // killed the interpreter for a singular A
                throw std::runtime_error(tinyformat::format(
                      "Chain::gs_energy_generalized: <psi|A|psi> = %g is not "
                      "positive mid-iteration (A is not positive "
                      "definite, or the sweep drove psi toward A's "
                      "near-null-space) -- cannot form a meaningful "
                      "generalized Rayleigh quotient",a_psi));
            double h_psi = innerC(wf0_,H_,wf0_).real();
            lam = h_psi/a_psi;
            }
        have_wf0_energy_ = false; // stale: wf0_ no longer optimizes plain <H_>
        return lam;
        }

    // The last excited_states() may have missed a level.
    bool
    excited_open() const { return excited_open_; }

    // A fresh start without its part along the states found. In a sector the
    // penalty of that part, many times the bandwidth, falls on the values of
    // an extra conserved charge that hold a state found: their weight was
    // lost in the first local solves, and with it the next level when it has
    // the same value of that charge.
    MPS
    orthogonal_start(std::vector<MPS> const& wfs) const
        {
        auto psi = fresh_start(maxm_);
        double left = 1.0;
        std::vector<MPS> terms{psi};
        for (auto const& w : wfs)
            {
            Cplx c = innerC(w,psi);
            left -= std::norm(c);
            if (c!=Cplx(0)) terms.push_back((-c)*w);
            }
        // the start lies in the span of the states found: nothing to keep
        if (terms.size()==1 || !(left>1e-6)) return psi;
        auto out = sum_states(terms,{"MaxDim",maxm_,"Cutoff",cutoff_});
        double nrm = std::sqrt(std::abs(innerC(out,out)));
        if (!(nrm>1e-3)) return psi;
        out /= nrm;
        return out;
        }

    // The start of an excited state. In a sector it takes a few sweeps with
    // one Davidson step per bond first. With dmrg_niter_ steps the first
    // bonds settled for one value of an extra conserved charge while the
    // rest of the chain was still random, often the wrong one, and no later
    // sweep leaves it. One step keeps all the values in the state until
    // their environments are good, and the lowest one then grows.
    MPS
    excited_start(MPO const& Hs, std::vector<MPS> const& wfs,
                  Sweeps const& sweeps, Args const& args) const
        {
        if (!has_sector_) return fresh_start(maxm_);
        auto psi = orthogonal_start(wfs);
        if (sweeps.nsweep()<2) return psi;
        auto slow = Sweeps(excited_slow_sweeps_);
        slow.maxdim() = sweeps.maxdim(1);
        slow.cutoff() = sweeps.cutoff(1);
        slow.niter() = 1;
        slow.noise() = sweeps.noise(1);
        fastlocal::dmrg(psi,Hs,wfs,slow,args);
        return psi;
        }

    ExcitedResult
    excited_states(int n, double scale_lagrange=1.0, bool do_gram_schmidt=false)
        {
        if (!have_H_) throw std::runtime_error("Chain::excited_states called before set_hamiltonian");
        if (!have_wf0_) gs_energy(); // ensure a ground state is available
        auto sweeps = make_sweeps();
        sweeps.niter() = excited_niter_;
        open_spin_charges(sweeps);
        std::vector<MPS> wfs;
        auto psi0 = wf0_;
        psi0.normalize();
        wfs.push_back(psi0);
        // With one energy for every state (one electron and no hopping) the
        // bandwidth is zero, and without a floor nothing keeps the states
        // apart: they came out as random vectors that overlap.
        double top = maximum_energy(), width = bandwidth();
        double floor = 1e-3*hunit_;
        if (hunit_==0.0 && width<=1e-10*std::abs(top)) // an MPO with one energy
            floor = 1e-3*std::abs(top);
        double weight = std::max(width,floor)*scale_lagrange;
        if (weight==0.0) weight = 1e-3*scale_lagrange; // H = 0 as an MPO
        // A charge penalty in H is in the bandwidth and in no level, and that weight
        // slows the sweeps down; a solve that ends in a state found before takes
        // it (chain.py, excited_states)
        double first = hmoving_>0.0 ? std::min(weight,10*hmoving_*scale_lagrange) : weight;
        // The overlap penalty is an energy, so it scales with the operator
        // the solver sees (see solver_hamiltonian()).
        auto Hs = solver_hamiltonian(H_);
        // Each solve looks for the lowest state orthogonal to those found, so
        // the energies come out in ascending order. One below an earlier one
        // means that a solve ended too high, in another value of a charge
        // that H conserves and the sector does not fix. So in a sector more
        // states are solved, at least one, until the last does not come out
        // among the n lowest; excited_open_ says that this did not happen.
        excited_open_ = false;
        std::vector<double> es{innerC(psi0,H_,psi0).real()};
        double tie = 1e-6*std::max(width,floor);
        bool more = n>1;
        while (more)
            {
            bool extra = (int)wfs.size()>=n;
            // A solve can end in a state already found, pushed up by the
            // penalty: where H conserves a charge that the sector does not
            // fix, no local solve leaves it. It is then done again from new
            // starts (chain.py's TRAPPED_WEIGHT).
            MPS psi1;
            double found = 0.0;
            // the stop is relative to the bandwidth, of which a large diagonal
            // term counts as in ScaleCap, and not below the rounding of the
            // local energies
            double full = std::max(width,floor)*hscale_up_;
            double scale = hmoving_>0 ? std::min(full,10*hmoving_*hscale_up_) : full;
            double rounding = std::numeric_limits<double>::epsilon()
                              *std::max(full,std::abs(top)*hscale_up_);
            for (int attempt=0;attempt<(extra ? 2 : excited_tries_);attempt++)
                {
                auto args = dmrg_args();
                args.add("Weight",(attempt==0 ? first : weight)*hscale_up_);
                psi1 = excited_start(Hs,wfs,sweeps,args);
                args.add("PreconditionFrom",(has_sector_ && sweeps.nsweep()>1) ? 1 : 2);
                args.add("Residual",excited_residual_);
                args.add("ScaleCap",10*hmoving_*hscale_up_); // groundstate.py's MOVING_SHARE
                args.add("Turn",has_large_terms());
                QuietStop obs(psi1,args,std::max(1e-12*scale,10*rounding));
                fastlocal::dmrg(psi1,Hs,wfs,sweeps,obs,args);
                if (obs.change>1e-9*scale)
                    {
                    // still moving after the last sweep: as many again
                    auto late = make_sweeps();
                    late.niter() = excited_niter_;
                    late.noise() = 0.0;
                    args.add("PreconditionFrom",1);
                    fastlocal::dmrg(psi1,Hs,wfs,late,obs,args);
                    }
                psi1.normalize();
                found = 0.0;
                for (auto& w : wfs) found += std::norm(innerC(w,psi1));
                if (found<=1e-2) break;
                }
            if (extra && found>1e-2) { excited_open_ = false; break; } // no state is left
            double e = innerC(psi1,H_,psi1).real();
            // the highest of the n-1 lowest excited states before this one
            // (the state held may be one set by hand)
            std::vector<double> low(es.begin()+1,es.end());
            std::sort(low.begin(),low.end());
            bool below = !low.empty() &&
                         e<low.at(std::min((int)low.size(),n-1)-1)-tie;
            wfs.push_back(psi1);
            es.push_back(e);
            excited_open_ = extra && below;
            more = (int)wfs.size()<n
                   || (has_sector_ && (int)wfs.size()<2*n+2 && (!extra || below));
            }
        if ((int)wfs.size()>n)
            {
            // the ground state of the session first, then the lowest others
            std::vector<int> k(wfs.size()-1);
            for (size_t i=0;i<k.size();i++) k[i] = int(i)+1;
            std::stable_sort(k.begin(),k.end(),[&](int a, int b) { return es[a]<es[b]; });
            std::vector<MPS> kept{wfs[0]};
            for (int i=0;i<n-1;i++) kept.push_back(wfs[k[i]]);
            wfs = kept;
            }
        if (do_gram_schmidt) wfs = gram_schmidt(wfs);
        ExcitedResult out;
        for (auto& wf : wfs)
            {
            out.fluctuations.push_back(energy_fluctuation(wf,H_));
            out.energies.push_back(innerC(wf,H_,wf).real());
            out.wavefunctions.push_back(wf);
            }
        return out;
        }

    // Non-Hermitian DMRG (NH-DMRG), mpscpp3-only: variationally optimizes a
    // biorthogonal left/right eigenpair (<psil|, |psir>) of a non-Hermitian
    // H, targeting the eigenvalue with the smallest real part (dmrgpy's
    // "ground state" convention for non-Hermitian Hamiltonians, matching
    // mpsalgebra's Arnoldi mode="GS"). Port of ITensorNHDMRG.jl
    // (https://github.com/tipfom/ITensorNHDMRG.jl) in its default
    // configuration: the "onesided" local solver (independent
    // Krylov-Schur solves, nh_krylov_schur, of A|x>=lambda|x> on the right
    // block and A^T|y>=lambda|y> on the left block, the left one anchored
    // to the right one's eigenvalue) combined with the "fidelity" truncation of Yamamoto et
    // al., Phys. Rev. B 105, 205125: both MPS are truncated with the
    // *same* isometry, obtained from the hermitian average
    // rho=(rho_l+rho_r)/2 of the left and right two-site reduced density
    // matrices. That shared isometry is what keeps psil and psir on
    // identical site *and* link Index objects throughout the sweep, which
    // in turn makes the projected two-site eigenproblem's input and
    // output spaces literally the same index space (the alternative
    // "biorthoblock" truncation of arXiv:2401.15000 needs a non-unitary
    // Schur/Sylvester transform per bond and is not ported). The adjoint
    // Hamiltonian arrives as its own term list, built on the Python side
    // via MultiOperator.get_dagger(), rather than reconstructing
    // dag(swapPrime(H)) index-by-index here -- it reuses build_mpo
    // unchanged and sidesteps v3's prime-level conventions entirely.
    // Starting the sweep's two MPS from the *same* normalized state (the
    // transposed left state wl = psir, see below) replaces the reference's
    // initial biorthogonalize! pass (a no-op for identical inputs); the two
    // states then diverge from the first bond update on, and
    // nh_biorthonormalize makes <psil|psir> = 1 at the end.
    //
    // Inside the sweep the left state is the reference's own, the
    // TRANSPOSED left eigenvector wl (H^T|wl> = lambda|wl>; ProjNHMPO's
    // second projector is dag(swapprime(conj(H))) = H^T), and the
    // adjoint psil = conj(wl) of the rest of dmrgpy is restored on the way
    // out: nhdmrg_one_sweep conjugates psil on entry and on exit, and
    // solves the left block against conj(HA) = H^T. The shared isometry
    // has to hold the right state and the sweep's left state, and for a
    // complex-symmetric H (every imaginary potential) wl is r itself, so
    // the transposed sweep keeps r's own Schmidt basis where the adjoint
    // one had to hold r and conj(r) at once. That, with the single-vector
    // restart of the old local Arnoldi, gave a sweep fixed point that is
    // not an eigenpair on the 10-site PT-symmetric XX chain, four
    // eigenvalues with one real part: relative residual 0.29 to 0.44, Re E
    // up to 0.03 below the spectrum (docs/audit_2026_11_15_hole_hunt.md,
    // finding 3; pyitensor/nhdmrg.py's module docstring has the
    // measurements of each half of the fix).
    // One full forward-then-backward NH-DMRG sweep against a fixed
    // (H, HA=H^dagger) pair, mutating psil/psir in place. Builds its own
    // two-sided environments from scratch every call (self-contained,
    // like dmrg.py's own _dmrg_one_sweep/pyitensor's
    // nhdmrg.py::_nhdmrg_one_sweep) rather than assuming any carried over
    // from a previous call -- needed by nhdmrg_generalized() below, whose
    // (H,HA) change every outer iteration, so environments from a
    // previous pair would be wrong. For nhdmrg()'s own multi-sweep loop
    // (same H,HA throughout), rebuilding every sweep instead of reusing
    // the previous sweep's own end-of-sweep environments is numerically
    // equivalent (both are the same deterministic function of the
    // current psil/psir, which don't change between sweep calls) at the
    // cost of one redundant O(N) environment build per sweep -- cheap
    // next to the O(N) per-bond Arnoldi solves each sweep already pays.
    // Returns the final bond's local eigenvalue (nhdmrg()'s own
    // within-sweep tie-break anchor; see Sel::SRTieBreak), starting the
    // anchor from (energy_hint, have_energy_hint) instead of always
    // (0, false) so a caller can continue anchoring across sweeps that
    // share the same (H, HA) -- nhdmrg() itself does,
    // nhdmrg_generalized() below deliberately does not (see its own
    // comment).
    Cplx
    nhdmrg_one_sweep(MPS& psil, MPS& psir, MPO const& H, MPO const& HA,
                      int krylovdim, int restarts, double noise,
                      Cplx energy_hint, bool have_energy_hint)
        {
        int N = sites_.length();
        Cplx energy = energy_hint;
        bool have_energy = have_energy_hint;
        // adjoint -> transposed left state, and H^T from the adjoint's
        // terms (conj, not dag: no Index arrow is to be reversed)
        for (int i=1;i<=N;++i) psil.ref(i) = conj(psil.A(i));
        MPO HT = HA;
        for (int i=1;i<=N;++i) HT.ref(i) = conj(HA.A(i));
        // Two-sided environments (bra wl', ket psir for H; roles swapped
        // for the transposed problem), one tensor per site; a
        // default-constructed ITensor stands for the scalar 1 past the
        // chain ends. L[i] covers sites 1..i, R[i] covers i..N.
        std::vector<ITensor> Lh(N+2), Rh(N+2), La(N+2), Ra(N+2);
        auto make_env = [&](std::vector<ITensor>& E, MPO const& W,
                            MPS const& ket, MPS const& bra, int i, int prev)
            {
            auto T = E[prev] ? E[prev]*ket.A(i) : ket.A(i);
            T *= W.A(i);
            T *= dag(prime(bra.A(i)));
            E[i] = T;
            };
        for (int i=N;i>=3;--i)
            {
            make_env(Rh,H,psir,psil,i,i+1);
            make_env(Ra,HT,psil,psir,i,i+1);
            }
        // Projected two-site operator at bond b: env legs and MPO output
        // legs all come out primed, so a single noPrime() maps the result
        // back onto the input's own index space (valid because psil and
        // psir share link indices -- see the fidelity note above).
        auto apply_proj = [&](MPO const& W, std::vector<ITensor> const& L,
                              std::vector<ITensor> const& R, int b, ITensor v)
            {
            if (L[b-1]) v *= L[b-1];
            v *= W.A(b);
            v *= W.A(b+1);
            if (R[b+2]) v *= R[b+2];
            v.noPrime();
            return v;
            };
        for (int ha=1;ha<=2;++ha)
        for (int bi=0;bi<N-1;++bi)
            {
            int b = (ha==1) ? 1+bi : N-1-bi;
            auto thl = psil.A(b)*psil.A(b+1);
            auto thr = psir.A(b)*psir.A(b+1);
            // smallest real part, with Re-degenerate candidates
            // tie-broken toward the previous bond's eigenvalue (see
            // arnoldi_smallest_real's Sel comment)
            auto er_thr = nh_krylov_schur(
                [&](ITensor const& v) { return apply_proj(H,Lh,Rh,b,v); },
                thr,krylovdim,restarts,
                have_energy ? Sel::SRTieBreak : Sel::SR,energy);
            // anchor the transposed solve to the right solve's eigenvalue
            // (H^T has H's spectrum, so the target is lambda itself)
            auto el_thl = nh_krylov_schur(
                [&](ITensor const& v) { return apply_proj(HT,La,Ra,b,v); },
                thl,krylovdim,restarts,
                Sel::Closest,er_thr.first);
            energy = er_thr.first;
            have_energy = true;
            thr = er_thr.second;
            thl = el_thl.second;
            thl /= norm(thl);
            thr /= norm(thr);
            // rescale so <thl|thr> = 1 with the conjugated overlap, as the
            // reference normalizes its (wl, r) pair: scale and phase only
            // set the size of the center tensors and the phase of the
            // noise term, rho_l and rho_r keep equal weight either way,
            // and nhdmrg() makes <psil|psir> = 1 once at the end (split
            // between the two states,
            // with the reference's separate real branch: for a real
            // negative overlap the complex branch's sqrt(conj(z))
            // lands on the wrong side of std::sqrt's branch cut and
            // would leave the overlap at -1 instead of +1)
            auto ov = eltC(dag(thl)*thr);
            if (std::abs(ov)>1e-12)
                {
                if (std::abs(ov.imag())<1e-14*std::abs(ov))
                    {
                    double sq = std::sqrt(std::abs(ov.real()));
                    thl /= sq;
                    thr /= (ov.real()<0 ? -sq : sq);
                    }
                else
                    {
                    thl /= std::sqrt(std::conj(ov));
                    thr /= std::sqrt(ov);
                    }
                }
            // fidelity truncation: hermitian average of the left and
            // right reduced density matrices over the indices kept on
            // the orthogonality-moving side of the bond
            auto keep = (ha==1) ? commonInds(psil.A(b),thl)
                                : commonInds(psil.A(b+1),thl);
            auto rl = thl;
            auto rr = thr;
            for (auto const& I : keep) { rl = prime(rl,I); rr = prime(rr,I); }
            rl *= dag(thl);
            rr *= dag(thr);
            auto rho = 0.5*(rl+rr);
            if (noise>0)
                {
                // reference's noiseterm(): cross term between the left
                // and right blocks, hermitized here since rho feeds a
                // hermitian eigensolver (the Julia fidelity path adds
                // it unhermitized and relies on eigen(ishermitian=true)
                // only reading one triangle)
                ITensor X = (ha==1) ? H.A(b) : H.A(b+1);
                if (ha==1 && Lh[b-1]) X = Lh[b-1]*X;
                if (ha==2 && Rh[b+2]) X = X*Rh[b+2];
                auto nt = (X*thl)*dag(noPrime(X*thr));
                rho += (noise/2.0)*(nt+dag(swapPrime(nt,0,1)));
                }
            ITensor U,D;
            diagPosSemiDef(rho,U,D,{"MaxDim",maxm_,"Cutoff",cutoff_,
                                    "Tags","Link,NH"});
            if (ha==1)
                {
                psil.ref(b) = U;
                psil.ref(b+1) = dag(U)*thl;
                psir.ref(b) = U;
                psir.ref(b+1) = dag(U)*thr;
                if (b<N-1)
                    {
                    make_env(Lh,H,psir,psil,b,b-1);
                    make_env(La,HT,psil,psir,b,b-1);
                    }
                }
            else
                {
                psil.ref(b+1) = U;
                psil.ref(b) = thl*dag(U);
                psir.ref(b+1) = U;
                psir.ref(b) = thr*dag(U);
                if (b>1)
                    {
                    make_env(Rh,H,psir,psil,b+1,b+2);
                    make_env(Ra,HT,psil,psir,b+1,b+2);
                    }
                }
            }
        // transposed -> adjoint left state
        for (int i=1;i<=N;++i) psil.ref(i) = conj(psil.A(i));
        return energy;
        }

    // Scales the pair so that <psil|psir> = 1, the factor split between
    // the two the way the per-bond normalization splits it (real branch
    // for a real negative overlap), on site 1, where both sweeps leave the
    // center. Inside the sweep the pair is normalized as the reference
    // normalizes its (wl, r) pair, which leaves <psil|psir> = wl^T r and
    // not 1. A vanishing overlap means left and right states of two
    // different eigenvalues; it throws, which nhdmrg.py's retry loop
    // treats as a bad draw (pyitensor/nhdmrg.py::_biorthonormalize).
    static void
    nh_biorthonormalize(MPS& psil, MPS& psir)
        {
        Cplx ov = innerC(psil,psir);
        if (!(std::abs(ov)>1e-14))
            throw std::runtime_error("Chain::nhdmrg: <psil|psir> collapsed to "
                  "~0 (or NaN): the left and right states belong to different "
                  "eigenvalues");
        Cplx fl, fr;
        if (std::abs(ov.imag())<1e-14*std::abs(ov))
            {
            double sq = std::sqrt(std::abs(ov.real()));
            fl = 1.0/sq;
            fr = 1.0/(ov.real()<0 ? -sq : sq);
            }
        else
            {
            Cplx sq = std::sqrt(ov);
            fl = 1.0/std::conj(sq);
            fr = 1.0/sq;
            }
        psil.ref(1) *= fl;
        psir.ref(1) *= fr;
        }

    // Non-Hermitian DMRG (NH-DMRG): the algorithm itself -- ITensorNHDMRG.jl
    // port, "onesided" local solver, "fidelity" truncation, the
    // biorthogonal-start rationale -- is documented on nhdmrg_one_sweep()
    // just above (this method is now a thin per-sweep driver around it, see
    // its own comment for why nhdmrg_one_sweep rebuilds environments fresh
    // every call rather than reusing them across sweeps here).
    NHDMRGResult
    nhdmrg(std::vector<MOTerm> const& terms_h,
           std::vector<MOTerm> const& terms_hadj,
           int krylovdim=20, int restarts=2,
           std::vector<std::vector<int>> const& plans={})
        {
        auto H = mpo_from_terms(terms_h);
        auto HA = mpo_from_terms(terms_hadj);
        // plans: product states (1-based site states) that the start of a
        // sector holds next to its random ones.
        // always a fresh random start (never wf0_): the non-Hermitian
        // energy is not a variational bound, so a rare stalled run can
        // only be detected by the caller's eigen-residual check and cured
        // by re-running -- which requires every run to draw its own
        // random initial state (see nhdmrg.py's retry loop)
        MPS psir = has_sector_ ? sector_mps(std::max(1,maxm_),plans)
                               : default_mps();
        psir.position(1);
        psir.normalize();
        // the sweep's transposed left state starts as psir itself, as the
        // reference starts from psil0 = psir0, so the adjoint psil starts
        // as its conjugate
        MPS psil = psir;
        for (int i=1;i<=sites_.length();++i) psil.ref(i) = conj(psir.A(i));
        Cplx energy = 0;
        bool have_energy = false;
        for (int sw=1;sw<=nsweeps_;++sw)
            {
            // mirrors make_sweeps(): noise only in the first half-schedule
            double noise = (sw<=nsweeps_/2) ? noise_ : 0.0;
            energy = nhdmrg_one_sweep(psil,psir,H,HA,krylovdim,restarts,
                    noise,energy,have_energy);
            have_energy = true;
            if (verbose_)
                printfln("NH-DMRG sweep %d energy = %.12f + %.12f i",
                         sw,energy.real(),energy.imag());
            }
        // both sweeps end at bond 1 with ortho "right": center at site 1
        psil.leftLim(0); psil.rightLim(2);
        psir.leftLim(0); psir.rightLim(2);
        nh_biorthonormalize(psil,psir);
        NHDMRGResult out;
        // definitive energy: the biorthogonal Rayleigh quotient of the
        // final pair (the last local eigenvalue tracks it but lags half a
        // bond update behind)
        out.energy = innerC(psil,H,psir)/innerC(psil,psir);
        out.psil = psil;
        out.psir = psir;
        return out;
        }

    // Non-Hermitian generalized-eigenvalue NH-DMRG: finds the smallest-
    // real-part lambda solving H|psi_R>=lambda*A|psi_R> (equivalently
    // H^dagger|psi_L>=conj(lambda)*A|psi_L>, since A is Hermitian) for a
    // possibly non-Hermitian H and a Hermitian positive-definite metric A
    // -- the non-Hermitian counterpart of gs_energy_generalized() above,
    // and a line-for-line port of pyitensor/nhdmrg.py's
    // nhdmrg_generalized() against this file's own nhdmrg_one_sweep
    // instead of the hand-rolled Python one. Same self-consistent
    // Lagrange-multiplier trick as gs_energy_generalized(), generalized
    // to a complex lambda and biorthogonal (rather than plain)
    // expectation values: minimizing (in the NH-DMRG sense -- smallest
    // real part, not a variational bound) subject to the metric
    // biorthogonal normalization <psi_L|A|psi_R>=1 gives stationarity
    // condition (H-lambda*A)|psi_R>=mu|psi_R>,
    // (H-lambda*A)^dagger|psi_L>=conj(mu)|psi_L> -- the *ordinary*
    // (<psi_L|psi_R>=1-normalized) NH-DMRG eigenproblem of the shifted
    // pair (H-lambda*A, HA-conj(lambda)*A) (note the adjoint shift uses
    // conj(lambda), not lambda: (lambda*A)^dagger=conj(lambda)*A^dagger=
    // conj(lambda)*A since A is Hermitian) -- exactly what one ordinary
    // NH-DMRG sweep already finds. At mu=0 this is precisely
    // H|psi_R>=lambda*A|psi_R>, so each outer iteration here (i) builds
    // Heff=H-lambda*A and HAeff=HA-conj(lambda)*A from the current lambda
    // estimate, (ii) runs one ordinary NH-DMRG sweep (nhdmrg_one_sweep,
    // unmodified) against them, then (iii) updates lambda to the
    // freshly-swept pair's generalized biorthogonal Rayleigh quotient
    // <psi_L|H|psi_R>/<psi_L|A|psi_R>. A=identity reduces this exactly to
    // plain nhdmrg().
    //
    // Each outer sweep's own within-sweep SRTieBreak anchor
    // (nhdmrg_one_sweep's energy_hint/have_energy_hint) restarts fresh
    // (target 0, no anchor) rather than carrying over from the previous
    // outer iteration -- same rationale as the Python port: (H,HA)
    // changes every outer iteration (unlike nhdmrg()'s own sweep loop,
    // which reuses the same fixed H/HA throughout and so *does* carry the
    // anchor across sweeps), so an anchor built for a different lambda's
    // shifted spectrum has no particular reason to still be meaningful
    // for the next one.
    //
    // No ITensor v3 dmrg() call is made anywhere in nhdmrg_one_sweep (the
    // two-site sweep is hand-rolled directly against arnoldi_smallest_real
    // and manual ITensor contractions, unlike gs_energy_generalized()'s
    // dmrg() call), so the short-chain SIGABRT crash gs_energy_generalized
    // guards against does not apply here -- confirmed directly, a 2-site
    // chain runs this method without aborting.
    //
    // lam0 (optional, NaN real part meaning "unset"): starting lambda
    // estimate; NaN (the default) instead seeds it from the fresh random
    // start's own generalized biorthogonal Rayleigh quotient.
    NHDMRGResult
    nhdmrg_generalized(std::vector<MOTerm> const& terms_h,
                        std::vector<MOTerm> const& terms_hadj,
                        std::vector<MOTerm> const& terms_a,
                        int krylovdim=20, int restarts=2,
                        Cplx lam0=Cplx(std::numeric_limits<double>::quiet_NaN(),0.0))
        {
        auto H = mpo_from_terms(terms_h);
        auto HA = mpo_from_terms(terms_hadj);
        auto A = mpo_from_terms(terms_a);
        MPS psir = default_mps();
        psir.position(1);
        psir.normalize();
        MPS psil = psir; // wl = psir in the sweep, as in nhdmrg()
        for (int i=1;i<=sites_.length();++i) psil.ref(i) = conj(psir.A(i));

        Cplx lam = lam0;
        if (std::isnan(lam.real()))
            {
            // the seed's own plain Rayleigh quotient, <psi0| on both sides
            Cplx a0 = innerC(psir,A,psir);
            Cplx h0 = innerC(psir,H,psir);
            lam = (std::abs(a0)>1e-14) ? h0/a0 : Cplx(0,0);
            }

        for (int sw=1;sw<=nsweeps_;++sw)
            {
            double noise = (sw<=nsweeps_/2) ? noise_ : 0.0;
            auto Heff = sum_mpo(H,(-lam)*A);
            auto HAeff = sum_mpo(HA,(-std::conj(lam))*A);
            nhdmrg_one_sweep(psil,psir,Heff,HAeff,krylovdim,restarts,noise,
                              Cplx(0,0),false);
            Cplx a_psi = innerC(psil,A,psir);
            if (!(std::abs(a_psi)>1e-14))
                // "!(>tol)", not "<tol": see gs_energy_generalized's
                // identical guard for why the negated form is needed to
                // also catch NaN.
                throw std::runtime_error("Chain::nhdmrg_generalized: <psi_L|A|psi_R> collapsed "
                      "to ~0 (or NaN) mid-iteration (A may not be positive "
                      "definite, or the sweep drove the biorthogonal pair "
                      "toward A's near-null-space) -- cannot form a "
                      "meaningful generalized Rayleigh quotient");
            Cplx h_psi = innerC(psil,H,psir);
            lam = h_psi/a_psi;
            if (verbose_)
                printfln("NH-DMRG-generalized sweep %d lambda = %.12f + %.12f i",
                         sw,lam.real(),lam.imag());
            }
        psil.leftLim(0); psil.rightLim(2);
        psir.leftLim(0); psir.rightLim(2);
        nh_biorthonormalize(psil,psir);
        NHDMRGResult out;
        out.energy = lam;
        out.psil = psil;
        out.psir = psir;
        return out;
        }

    std::complex<double>
    vev(std::vector<MOTerm> const& terms, MPS const& wf, int npow=1)
        {
        require_sites(wf,"vev");
        auto A = mpo_from_terms(terms);
        auto psi = wf;
        psi /= sqrt(innerC(psi,psi).real()); // normalize
        Cplx c = 0;
        if (npow==1) { c = innerC(psi,A,psi); }
        if (npow>1)
            {
            auto psi1 = psi;
            for (int i=0;i<npow-1;i++)
                psi1 = apply_mpo(A,psi1,{"MaxDim",maxm_,"Cutoff",cutoff_});
            c = innerC(psi,A,psi1);
            }
        return c;
        }

    MPS
    apply_operator(std::vector<MOTerm> const& terms, MPS const& wf)
        {
        require_sites(wf,"apply_operator");
        auto A = mpo_from_terms(terms);
        auto args = Args("Cutoff",cutoff_,"MaxDim",maxm_);
        return apply_mpo(A,wf,args);
        }

    // terms|wf> for an operator that changes the conserved charge, built
    // without AutoMPO, which aborts the process on a term of nonzero QN
    // flux. The caller normalizes `terms` (Sx/Sy written as S+/S-, equal
    // strings combined), and every term must change the charge by the same
    // dq; both are checked here again and refused with
    // std::invalid_argument. Each term is applied to a copy of the state as
    // single-site operators: the factors on one site act rightmost first,
    // as they are written, and a term whose same-site product vanishes is
    // skipped. Each applied term is brought to the orthogonality centre on
    // site 1, which also gathers its flux there (svd leaves U and V without
    // flux), because ITensor's sum adds the site tensors of its operands
    // as they are and would mix two fluxes on one tensor without a check.
    // The terms are then summed at `maxm` and `cutoff`. Without a sector
    // the same route runs on the dense sites, where it is apply_operator()
    // up to truncation. A state of zero norm comes back when every term
    // annihilates wf.
    MPS
    apply_charged_terms(std::vector<MOTerm> const& terms, MPS const& wf,
                        int maxm, double cutoff)
        {
        require_sites(wf,"apply_charged_terms");
        if (maxm<1)
            throw std::invalid_argument("Chain::apply_charged_terms: maxm must be at least 1");
        int N = length(wf);
        // the reference form: right-orthogonal, centre and flux on site 1
        auto base = wf;
        base.leftLim(0);
        base.rightLim(N+1);
        base.position(1,{"Cutoff",0.0});
        Real wnorm2 = sqr(norm(base(1)));
        std::vector<MPS> applied;
        QN total0;
        bool have_total = false;
        MPS zero_state;
        bool have_zero_state = false;
        for (auto const& t : terms)
            {
            if (t.coef==Cplx(0.,0.)) continue;
            // the factors of each site, in the order they are written
            std::map<int,std::vector<std::string>> by_site;
            QN tq;
            for (auto const& f : t.factors)
                {
                if (f.site<1 || f.site>N)
                    throw std::invalid_argument(tinyformat::format(
                        "Chain::apply_charged_terms: the term %s has a factor "
                        "on site %d, outside 1..%d",term_string(t),f.site,N));
                if (has_sector_)
                    {
                    QN q;
                    if (!op_charge(f.name,f.site,q))
                        throw std::invalid_argument(tinyformat::format(
                            "Conserved-sector mode (%s): operator \"%s\" at "
                            "site %d carries no definite charge, so it cannot "
                            "be applied while a sector is set. Write it with "
                            "S+/S- (or Cdag/C) instead.",
                            sector_string(),f.name,f.site));
                    tq = tq + q;
                    }
                by_site[f.site].push_back(f.name);
                }
            bool vanishes = false;
            for (auto const& kv : by_site)
                if (kv.second.size()>1 && same_site_product_vanishes(kv.first,kv.second))
                    { vanishes = true; break; }
            if (vanishes) continue;
            if (has_sector_)
                {
                if (!have_total) { total0 = tq; have_total = true; }
                else if (!qn_is_zero(tq-total0))
                    throw std::invalid_argument(tinyformat::format(
                        "Conserved-sector mode (%s): the term %s changes the "
                        "charge by %s, and an earlier term by %s; "
                        "apply_charged_terms takes terms of one charge only",
                        sector_string(),term_string(t),qn_string(tq),
                        qn_string(total0)));
                }
            auto psi = base;
            bool zero_tensor = false;
            for (auto const& kv : by_site)
                {
                int j = kv.first;
                auto T = psi(j);
                for (auto it=kv.second.rbegin();it!=kv.second.rend();++it)
                    {
                    T *= sites_.op(*it,j);
                    T.noPrime("Site");
                    }
                if (norm(T)==0.0) zero_tensor = true;
                psi.ref(j) = T;
                }
            psi.ref(1) *= t.coef;
            Real n2 = zero_tensor ? 0.0 : innerC(psi,psi).real();
            if (!(n2 > 1e-28*std::norm(t.coef)*wnorm2))
                {
                // this term annihilates wf: an SVD of it would meet an
                // empty block structure, so it is left out of the sum
                if (!have_zero_state) { zero_state = psi; have_zero_state = true; }
                continue;
                }
            // ref() widened the limits over the sites it changed, and the
            // sites to their right are still those of base, without flux
            psi.position(1,{"Cutoff",0.0});
            if (has_sector_ && !applied.empty() &&
                !qn_is_zero(div(psi(1))-div(applied.front()(1))))
                throw std::runtime_error(tinyformat::format(
                    "Conserved-sector mode (%s): the applied term %s does not "
                    "carry the flux of the first applied term",
                    sector_string(),term_string(t)));
            applied.push_back(psi);
            }
        if (applied.empty())
            {
            // every term vanishes on wf: a state of zero norm, with the
            // flux of the operator when one term was applied at all
            auto out = have_zero_state ? zero_state : base;
            out.ref(1) *= 0.0;
            return out;
            }
        if (applied.size()==1) return applied.front();
        return sum_states(applied,{"MaxDim",maxm,"Cutoff",cutoff});
        }

    std::complex<double>
    overlap_mps(MPS const& wf1, MPS const& wf2) const
        {
        // innerC replaces the site indices of the bra by those of the ket,
        // which checks the dimensions only: a QN state against a dense one
        // crashed the process there (2026-12-19). Python converts such a
        // pair before it gets here (mpsinterop.py); this is the backstop.
        bool same = (length(wf1)==length(wf2));
        for (int j=1; same && j<=length(wf1); ++j)
            same = same_qn_blocks(siteIndex(wf1,j),siteIndex(wf2,j));
        if (!same)
            throw std::invalid_argument("Chain::overlap: the two states have different "
                  "site indices (a conserved-sector state and a dense one, or states of "
                  "chains with other sites). Bring both to one storage first, with "
                  "chain.import_mps() or promote_mps().");
        return innerC(wf1,wf2);
        }

    std::complex<double>
    overlap_aMb(MPS const& wf1, std::vector<MOTerm> const& terms, MPS const& wf2) const
        {
        require_sites(wf2,"overlap_aMb");
        auto A = mpo_from_terms(terms);
        return innerC(wf1,A,wf2);
        }

    MPS
    sum_mps(MPS const& wf1, MPS const& wf2) const
        {
        require_same_sites(wf1,wf2,"sum_mps");
        if (state_sketch_from(2,SKETCH_SUM_STATES))
            return sum_mps_weighted({wf1,wf2},{1.0,1.0});
        return sum_states(wf1,wf2,{"MaxDim",maxm_,"Cutoff",cutoff_});
        }

    // sum_k coefs[k]*wfs[k] at the chain's maxm_/cutoff_. method
    // "pairwise" (the default) is ITensor's sum(std::vector<MPS>), a tree
    // of pairwise sums, each truncated by MPS::orthogonalize() relative to
    // its partial sum, so a sum whose coefficients cancel loses the small
    // part: [A, B, A] with [M, 1, -M] comes back 1.4e-2 off B at M = 1e5 on
    // 10 sites. method "exact" is the direct sum of all the operands,
    // made canonical with nothing truncated (exact_sum_right_canonical)
    // and truncated once by the sweep of position(N): the Ritz vectors of
    // nhlevels.py, whose coefficients cancel between nearly parallel
    // states. It holds (sum of bond dimensions) x d x (bond dimension) per
    // site, so the ESR Krylov basis of hundreds of states keeps the
    // default. Dense indices only.
    MPS
    sum_mps_weighted(std::vector<MPS> const& wfs,
                     std::vector<Cplx> const& coefs,
                     std::string const& method = "pairwise") const
        {
        if (wfs.empty() || wfs.size()!=coefs.size())
            throw std::invalid_argument("Chain::sum_mps_weighted: need as many coefficients as states, at least one");
        if (method!="pairwise" && method!="exact")
            throw std::invalid_argument("Chain::sum_mps_weighted: unknown method '"+method+"' (have: pairwise, exact)");
        for (auto const& w : wfs) require_same_sites(wfs[0],w,"sum_mps_weighted");
        // the sketch is linear in the number of states, and finds a sum that
        // cancels to the rounding of its terms, as the exact sum does
        if (wfs.size()>1 && state_sketch_from((int)wfs.size(),
                                        method=="exact" ? 0 : SKETCH_SUM_STATES))
            {
            std::vector<sketch::Term> t;
            for (size_t k=0;k<wfs.size();++k) t.push_back({coefs[k],nullptr,&wfs[k]});
            std::mt19937_64 own(0);
            return compress_states(t,maxm_,cutoff_,sketch_rng(own));
            }
        std::vector<MPS> terms;
        for (size_t k=0;k<wfs.size();++k)
            {
            MPS t = wfs[k];
            t *= coefs[k];
            terms.push_back(t);
            }
        if (terms.size()==1) return terms[0];
        if (method=="pairwise") return sum_states(terms,{"MaxDim",maxm_,"Cutoff",cutoff_});
        reject_sector("sum_mps_weighted(method=\"exact\")");
        auto out = exact_sum_right_canonical(terms);
        int N = length(out);
        if (N>1) out.position(N,{"MaxDim",maxm_,"Cutoff",cutoff_});
        return out;
        }

    // sum_k (a_k A + b_k)|x_k> at maxm_/cutoff_: one sketched sum, truncated
    // once, where the session takes the sketch, and the applies and then the
    // sum elsewhere. A zero coefficient costs nothing. As "python"'s
    // Chain.combination.
    MPS
    combination(MPO const& A, std::vector<MPS> const& xs,
                std::vector<Cplx> const& a, std::vector<Cplx> const& b) const
        {
        if (xs.empty() || xs.size()!=a.size() || xs.size()!=b.size())
            throw std::invalid_argument("Chain::combination: need as many coefficients of each kind as states, at least one");
        for (auto const& x : xs) require_sites(A,x,"combination");
        std::vector<sketch::Term> t;
        for (size_t k=0;k<xs.size();++k) if (a[k]!=Cplx(0)) t.push_back({a[k],&A,&xs[k]});
        for (size_t k=0;k<xs.size();++k) if (b[k]!=Cplx(0)) t.push_back({b[k],nullptr,&xs[k]});
        if (t.empty()) return scale_mps(xs[0],0.0);
        if (t[0].K && takes_state_sketch())
            {
            std::mt19937_64 own(0);
            return compress_states(t,maxm_,cutoff_,sketch_rng(own));
            }
        std::vector<MPS> ys;
        std::vector<Cplx> cs;
        for (auto const& z : t)
            {
            ys.push_back(z.K ? apply_mpo(A,*z.x,{"MaxDim",maxm_,"Cutoff",cutoff_}) : *z.x);
            cs.push_back(z.c);
            }
        return sum_mps_weighted(ys,cs);
        }

    // ||A x - b|| formed exactly, which is how mpsalgebra.check_bicgstab
    // measures a BiCGSTAB answer: A x with nothing truncated
    // (exact_apply_mpo, bond dimension D_A D_x), the direct sum with -b
    // made canonical with nothing truncated (exact_sum_right_canonical),
    // and the norm of the centre tensor on site 1. The density-matrix
    // applyMPO overstates a converged residual next to a level up to 2e6
    // times (0.54 against 2.4e-7 on 8 sites at ||x||/||b|| = 9e7), and
    // <r|r> by innerC is a difference of numbers of order ||b||^2. The MPO
    // is built at mpomaxm_, which the check lifts. Dense indices only,
    // and with the sketch a conserved sector too.
    // With the sketch A x - b is compressed to a weight of 1e-3, shared by
    // the bonds, as "python"'s residual_norm does: low by less than 1%, with
    // no floor either, at a cost linear in the bond dimension of A.
    double
    residual_norm(std::vector<MOTerm> const& terms, MPS const& x,
                  MPS const& b) const
        {
        if (!takes_state_sketch()) reject_sector("residual_norm");
        require_sites(x,"residual_norm");
        auto A = mpo_from_terms(terms);
        return residual_with(A,x,b);
        }

    // Rescale an MPS by a complex number. ITensor's own operator*=(MPS,Cplx)
    // multiplies a *single* site tensor (mps.cc: x.ref(x.leftLim()+1) *= z),
    // so this is O(chi^2 d) with no contraction, no bond growth and no
    // truncation. It exists because mps.py's MPS.__mul__ used to express
    // "multiply a wavefunction by a number" as a one-term "Id" AutoMPO sent
    // through apply_operator() -- i.e. a full truncating MPO sweep over the
    // whole chain per scalar. Measured on a 16-site Heisenberg CVM run
    // (cvm.py, cvm_maxm=40), that accounted for 15.4 s of 43.8 s: the CG
    // recurrence rescales an MPS five times per iteration, so a third of the
    // solver's wall time was spent applying identity operators.
    MPS
    scale_mps(MPS const& wf, Cplx z) const
        {
        auto out = wf;
        out *= z;
        return out;
        }

    MPS
    conjugate(MPS const& wf) const
        {
        auto out = wf;
        for (int i=0;i<out.length();++i) out.Aref(i+1).conj();
        return out;
        }

    std::vector<std::complex<double>>
    reduced_dm(MPS const& wf, int site) const
        {
        if (site<1 || site>length(wf))
            throw std::invalid_argument(tinyformat::format("Chain::reduced_dm: "
                  "the site has to be in 1..%d, got %d",length(wf),site));
        auto psi = wf;
        // normalized by the norm, not the squared norm the original
        // divided by (see the note in mpscpp2/chain_session.h: it made
        // get_rdm() exactly rho/c^2 for a set state c*s)
        double nrm2 = innerC(psi,psi).real();
        if (nrm2 > 0.0) psi /= std::sqrt(nrm2);
        psi.position(site);
        auto ir = commonIndex(psi.A(site),psi.A(site+1));
        auto rho = psi.A(site)*dag(prime(psi.A(site),sites_.si(site),ir));
        for (int k=site+1;k<=psi.length();++k)
            {
            rho *= psi.A(k);
            rho *= dag(prime(psi.A(k),TagSet("Link")));
            }
        // Read the dim*dim matrix elements out explicitly, by index,
        // rather than with rho.visit(): visit() enumerates only the
        // *stored* elements, which for QN-carrying site indices
        // (set_conserved_sector) is a handful of 1x1 blocks rather than
        // the full dim*dim, so the caller in bindings.cc used to copy a
        // short vector into an uninitialized (dim,dim) array -- values
        // landing at the wrong offsets and the rest of the array left as
        // whatever was on the heap (confirmed by poisoning it: the poison
        // bytes came back inside the "density matrix"). Element (a,b) is
        // <a|rho|b>, matching the site-operator convention op_charge()
        // documents (unprimed = in, primed = out) and the ordering
        // pyitensor's own reduced_dm() produces.
        auto s = sites_.si(site);
        int d = dim(s);
        std::vector<std::complex<double>> out;
        out.reserve(d*d);
        for (int a=1;a<=d;a++)
        for (int b=1;b<=d;b++)
            out.push_back(eltC(rho,s(a),prime(s)(b)));
        return out;
        }

    MPS
    exponential_apply(std::vector<MOTerm> const& terms, MPS const& wf,
                       std::complex<double> tau, int nsteps) const
        {
        require_sites(wf,"exponential_apply");
        SketchStream stream(*this); // one generator over the steps
        auto H = mpo_from_terms(terms);
        auto taui = tau/double(nsteps);
        auto expH = custom_exp(H,taui);
        auto args = Args("Cutoff",cutoff_,"MaxDim",maxm_);
        auto psi1 = wf;
        for (int it=1;it<=nsteps;it++) psi1 = apply_mpo(expH,psi1,args);
        return psi1;
        }

    MPO
    build_operator(std::vector<MOTerm> const& terms) const
        {
        return mpo_from_terms(terms);
        }

    // The Hamiltonian MPO in physical units, for the tangent-space Krylov
    // method (submode="TASK"), which reads its site tensors from Python.
    MPO const&
    hamiltonian_mpo() const
        {
        if (!have_H_) throw std::runtime_error("Chain::hamiltonian_mpo called before set_hamiltonian");
        return H_;
        }

    MPS
    apply_pure_operator(MPO const& A, MPS const& wf) const
        {
        require_sites(A,wf,"apply_pure_operator");
        auto args = Args("Cutoff",cutoff_,"MaxDim",maxm_);
        return apply_mpo(A,wf,args);
        }

    MPO
    multiply_operators(MPO const& A, MPO const& B) const
        {
        // the operator product A*B, B acting first. mult_mpo(X,Y) is Y*X
        // (nmultMPO applies X to the ket first, see mult_mpo below), so
        // the arguments are swapped here, the one asymmetric caller
        return mult_mpo(B,A);
        }

    // Public wrapper around the private sum_mpo() helper below (mirrors
    // multiply_operators()/mult_mpo() just above), exposed so StaticOperator
    // on the Python side can add two already-built MPOs directly.
    MPO
    sum_operators(MPO const& A, MPO const& B) const
        {
        return sum_mpo(A,B);
        }

    // Scalar multiple of an already-built MPO -- a plain tensor rescale
    // (multiplies one site's tensor by z), not a contraction, so unlike
    // multiply_operators()/sum_mpo() this doesn't touch bond dimension.
    // Exposed so StaticOperator can implement negation/subtraction on top
    // of sum_operators(), mirroring how Julia's `-(A,B) = +(A,-B)` for
    // MPS/MPO in ITensorMPS.jl's abstractmps.jl reduces to `+` plus a
    // scalar multiple.
    MPO
    scale_operator(MPO const& A, Cplx z) const
        {
        return z*A;
        }

    // Mirrors multmpo.h's trace_mpo_operator() task / operators.h's
    // trace_mpo() (Tr[A] = <Id|A>); v3 provides this directly via traceC()
    // instead of needing to build an explicit identity MPO first.
    std::complex<double>
    trace_operator(MPO const& A) const
        {
        return traceC(A);
        }

    MPO
    hermitian_operator(MPO const& A) const
        {
        auto out = A;
        for (auto j : range1(out.length())) out.Aref(j) = dag(swapPrime(out.A(j),0,1,TagSet("Site")));
        return out;
        }

    std::complex<double>
    overlap_aMb_operator(MPS const& wf1, MPO const& A, MPS const& wf2) const
        {
        require_sites(A,wf2,"overlap_aMb_operator");
        return innerC(wf1,A,wf2);
        }

    double
    bond_entropy(MPS const& wf, int b) const
        {
        if (b<1 || b>=length(wf))
            throw std::invalid_argument(tinyformat::format("Chain::bond_entropy: "
                  "the bond has to be in 1..%d, got %d",length(wf)-1,b));
        auto psi = wf;
        psi.position(b);
        ITensor twosite = psi.A(b)*psi.A(b+1);
        auto U = psi.A(b);
        ITensor S,V;
        auto spectrum = svd(twosite,U,S,V);
        double SvN = 0.0;
        for (auto p : spectrum.eigs()) if (p>1E-12) SvN += -p*std::log(p);
        return SvN;
        }

    TimeEvolutionResult
    quench(std::vector<MOTerm> const& terms_h,
           std::vector<MOTerm> const& terms_i,
           std::vector<MOTerm> const& terms_j,
           int nt, double dt, bool fit_td=true)
        {
        if (!have_wf0_) gs_energy();
        SketchStream stream(*this); // one generator over the steps
        auto H = mpo_from_terms(terms_h);
        auto args = Args("Cutoff",cutoff_,"MaxDim",maxm_);
        double EGS = innerC(wf0_,H,wf0_).real()/innerC(wf0_,wf0_).real();
        auto ampo = ampo_from_terms(terms_h);
        ampo += -EGS,"Id",1;
        auto expH = evoloperator(to_mpo_unit(ampo),dt);
        auto A1 = mpo_from_terms(terms_i);
        auto A2 = mpo_from_terms(terms_j);
        auto psi1 = apply_mpo(A1,wf0_,args);
        auto psi2 = apply_mpo(A2,wf0_,args);
        double norm0 = state_norm(psi1);
        TimeEvolutionResult out;
        for (int it=0;it<nt;it++)
            {
            // Measure *before* evolving, so correlator[k] is C(k*dt),
            // matching the ts=[0,dt,...,(nt-1)*dt] grid timedependent.py
            // pairs it with -- see the "measure before evolving" comment
            // on evolution_dmrg_DC() there for why the old
            // evolve-then-measure order was a real (not cosmetic) bug.
            out.correlator.push_back(innerC(psi2,psi1));
            if (fit_td) psi1 = apply_mpo(expH,psi1,psi1,args);
            else psi1 = apply_mpo(expH,psi1,args);
            restore_norm(psi1,norm0);
            }
        out.final_wf = psi1;
        return out;
        }

    TimeEvolutionResult
    evolve_and_measure(std::vector<MOTerm> const& terms_h,
                        std::vector<MOTerm> const& terms_op,
                        MPS const& wf, int nt, double dt, bool fit_td=true)
        {
        require_sites(wf,"evolve_and_measure");
        SketchStream stream(*this); // one generator over the steps
        auto args = Args("Cutoff",cutoff_,"MaxDim",maxm_);
        auto ampo = ampo_from_terms(terms_h);
        auto expH = evoloperator(to_mpo_unit(ampo),dt);
        auto A = mpo_from_terms(terms_op);
        // the state of a non-Hermitian H keeps the norm it starts with, as
        // in evolve_and_measure_tdvp()
        bool keep = !cbe::mpo_is_hermitian(mpo_from_terms(terms_h));
        auto psi = wf;
        double norm0 = state_norm(psi);
        TimeEvolutionResult out;
        for (int it=0;it<nt;it++)
            {
            // Measure *before* evolving, so correlator[k] is C(k*dt),
            // matching the ts=[0,dt,...,(nt-1)*dt] grid timedependent.py
            // pairs it with -- see the "measure before evolving" comment
            // on evolution_dmrg_DC() there for why the old
            // evolve-then-measure order was a real (not cosmetic) bug.
            out.correlator.push_back(innerC(psi,A,psi));
            if (fit_td) psi = apply_mpo(expH,psi,psi,args);
            else psi = apply_mpo(expH,psi,args);
            if (keep)
                {
                restore_norm(psi,norm0);
                }
            }
        out.final_wf = psi;
        return out;
        }

    // Applies one Taylor-expanded exp(z*H) step (evoloperator() below,
    // see its own comment for the pre-existing z^3/6-uses-H2-not-H3
    // quirk this preserves unchanged) to wf, given an already-built MPO
    // H and a possibly-complex z -- exposed for callers (tdz.py's "TDZ"
    // complex-time-evolution dynamical correlator) that need a
    // per-step-varying complex increment, unlike quench()/
    // evolve_and_measure() above, which use one fixed real dt for their
    // whole internal loop. mpscpp2 (which has no TDVP) uses this same
    // method as its only route to TDZ; here it's a cross-check /
    // non-TDVP alternative to the public tdvp_step() below.
    MPS
    evolve_taylor_step(MPO const& H, MPS const& wf, Cplx z) const
        {
        require_sites(H,wf,"evolve_taylor_step");
        auto expH = evoloperator(H,z);
        auto args = Args("Cutoff",cutoff_,"MaxDim",maxm_);
        return apply_mpo(expH,wf,args);
        }

    // The start rule of the two-site loops that build their own start
    // (2026-12-18b audit), the port of pyitensor/chain.py's
    // _start_takes_expansion and _expand_start. A two-site update sees a
    // term only through the two sites it updates, so when the start is an
    // eigenstate of the occupation of an end orbital and every term that
    // changes it skips a site (Cdag_0|GS> on Spinful_Fermionic_Chain), no
    // sweep and no step ever opens the bond: <n_0> stayed 1, and the
    // spectral function of the end orbital was 0.54 to 0.78 of its peak
    // off by the quench, the resolvent sweeps and apply_inverse_sweep.
    // The start then takes a global subspace expansion of Krylov order
    // START_GSE_ORDER (mettsvev.GSE_ORDER) at START_GSE_CUTOFF
    // (timedependent.START_GSE_CUTOFF, the TDVP_GSE default, never
    // cutoff_), each Krylov vector at maxm_, as
    // timedependent._evolve_with_start_expansion takes it.
    static constexpr int START_GSE_ORDER = 3;
    static constexpr double START_GSE_CUTOFF = 1E-8;
    static constexpr int START_GSE_STEPS = 2;

    // Whether a term acts on sites further apart than two neighbours,
    // the predicate of vevtk/mettsvev.expansion_order (timedependent.
    // terms_skip_a_site), "Id" factors left out.
    static bool
    terms_skip_a_site(std::vector<MOTerm> const& terms)
        {
        for (auto const& t : terms)
            {
            bool any = false;
            int lo = 0, hi = 0;
            for (auto const& f : t.factors)
                {
                if (f.name=="Id") continue;
                if (!any) { lo = hi = f.site; any = true; }
                lo = std::min(lo,f.site);
                hi = std::max(hi,f.site);
                }
            if (any && hi-lo>1) return true;
            }
        return false;
        }

    // Whether some bond of psi is below min(cap, the local space on
    // either side) (timedependent.bonds_below_full).
    static bool
    bonds_below_full(MPS const& psi, int cap)
        {
        int n = length(psi);
        for (int b=1; b<n; ++b)
            {
            long full = cap;
            long left = 1, right = 1;
            for (int i=1; i<=b && left<full; ++i) left *= dim(siteIndex(psi,i));
            for (int i=b+1; i<=n && right<full; ++i) right *= dim(siteIndex(psi,i));
            full = std::min(full,std::min(left,right));
            if ((long)dim(linkIndex(psi,b)) < full) return true;
            }
        return false;
        }

    // Whether the start psi of a loop whose terms are `terms` takes the
    // expansion: a term skips a site, and some bond of psi is below full
    // at the cap. A nearest-neighbour chain never does, and keeps its
    // numbers bit for bit.
    static bool
    start_takes_expansion(std::vector<MOTerm> const& terms, MPS const& psi,
                          int cap)
        {
        return length(psi)>=2 && terms_skip_a_site(terms) &&
               bonds_below_full(psi,cap);
        }

    // psi after one such expansion, the same state. An expansion that
    // throws is skipped and counted with the certificate's rejections,
    // which the Python caller warns on (gse.warn_session_rejections).
    MPS
    expand_start(MPO const& H, MPS const& psi) const
        {
        try
            {
            return global_subspace_expand(H,psi,START_GSE_ORDER,
                                          START_GSE_CUTOFF,maxm_);
            }
        catch (std::exception const&)
            {
            ++gse_rejections_;
            return psi;
            }
        }

    // The fresh start of a DMRG solve, of bond dimension m. In a sector the
    // noise term is what opens the bonds of a term that skips a site; without
    // it the start takes an expansion, and half of each bond is left free for
    // the new directions.
    MPS
    fresh_start(int m) const
        {
        bool expand = has_sector_ && noise_==0.0 && h_skips_a_site_
                      && maxm_>=2 && sites_.length()>=2;
        auto psi = default_mps(expand ? maxm_/2 : m);
        if (expand && bonds_below_full(psi,maxm_)) psi = expand_sector_start(psi);
        return psi;
        }

    // The start of a sector solve after such an expansion under H - <H>.
    // An eigenstate opens nothing and comes back as it is: its Krylov
    // vectors vanish, and a zero state has no block in a sector. A rejected
    // expansion leaves the start of an ordinary solve, so it is not counted.
    MPS
    expand_sector_start(MPS const& psi) const
        {
        double n0 = innerC(psi,psi).real();
        double e = innerC(psi,H_,psi).real()/n0;
        double h2 = innerC(H_,psi,H_,psi).real()/n0;
        if (!(h2-e*e > 1E-12*h2)) return psi;
        MPO K = H_;
        if (e!=0.0)
            {
            auto ampo = AutoMPO(sites_);
            ampo += -e,"Id",1;
            K = sum_mpo(H_,to_mpo_unit(ampo));
            }
        int rejections = gse_rejections_;
        auto out = expand_start(K,psi);
        gse_rejections_ = rejections;
        return out;
        }

    // TDVP counterparts of quench()/evolve_and_measure() above: same
    // physics (real-time evolution under H_, same EGS-shift convention in
    // quench_tdvp() so results are directly comparable to the MPO-Taylor
    // backup), but each per-step evolution is done with two-site TDVP
    // (tdvp_step(), see its comment below) instead of applying the
    // Taylor-expanded evoloperator() MPO. No fit_td flag: TDVP has no
    // MPO-fit variant. quench_tdvp() and quench_tdvp_cbe() expand their
    // start A|GS> before each of the first START_GSE_STEPS steps when it
    // takes the expansion (start_takes_expansion);
    // evolve_and_measure_tdvp() leaves that to its Python caller
    // (timedependent._evolve_with_start_expansion).
    TimeEvolutionResult
    quench_tdvp(std::vector<MOTerm> const& terms_h,
                std::vector<MOTerm> const& terms_i,
                std::vector<MOTerm> const& terms_j,
                int nt, double dt)
        {
        if (!have_wf0_) gs_energy();
        auto H = mpo_from_terms(terms_h);
        auto args = Args("Cutoff",cutoff_,"MaxDim",maxm_);
        double EGS = innerC(wf0_,H,wf0_).real()/innerC(wf0_,wf0_).real();
        auto ampo = ampo_from_terms(terms_h);
        ampo += -EGS,"Id",1;
        auto Hshift = to_mpo_unit(ampo);
        auto A1 = mpo_from_terms(terms_i);
        auto A2 = mpo_from_terms(terms_j);
        auto psi1 = apply_mpo(A1,wf0_,args);
        auto psi2 = apply_mpo(A2,wf0_,args);
        double norm0 = state_norm(psi1);
        int nexpand = start_takes_expansion(terms_h,psi1,maxm_)
                    ? START_GSE_STEPS : 0;
        TimeEvolutionResult out;
        for (int it=0;it<nt;it++)
            {
            // Measure *before* evolving, so correlator[k] is C(k*dt),
            // matching the ts=[0,dt,...,(nt-1)*dt] grid timedependent.py
            // pairs it with -- see the "measure before evolving" comment
            // on evolution_dmrg_DC() there for why the old
            // evolve-then-measure order was a real (not cosmetic) bug.
            out.correlator.push_back(innerC(psi2,psi1));
            if (it<nexpand) psi1 = expand_start(Hshift,psi1);
            psi1 = tdvp_step(Hshift,psi1,dt);
            restore_norm(psi1,norm0);
            }
        out.final_wf = psi1;
        return out;
        }

    TimeEvolutionResult
    evolve_and_measure_tdvp(std::vector<MOTerm> const& terms_h,
                             std::vector<MOTerm> const& terms_op,
                             MPS const& wf, int nt, double dt,
                             int hermitian=-1)
        {
        require_sites(wf,"evolve_and_measure_tdvp");
        auto H = mpo_from_terms(terms_h);
        auto A = mpo_from_terms(terms_op);
        auto psi = wf;
        // Lanczos local steps for a Hermitian H, Arnoldi otherwise, decided
        // once: the Lanczos applyExp() drops the imaginary part of
        // <q|H|q>, so it needs a number of iterations that grows with the
        // loss of the whole state and stops unconverged at its cap.
        // hermitian is 1 or 0 where the caller knows, -1 to test the MPO.
        bool arnoldi = hermitian!=1
                       && (hermitian==0 || !cbe::mpo_is_hermitian(H));
        // tdvp_step() passes {"DoNormalize",true}, so without restoring the
        // input norm after every step this silently rescaled the whole
        // trajectory by 1/||wf||^2 for any non-unit-norm start -- exactly
        // what evolution_ABA() hands in (wfA = A*wf, for a non-unitary A).
        // C(0) was still right (the loop measures before evolving), so the
        // error looked like a discontinuity at the first step rather than
        // an overall factor: on a 5-site XXZ chain with A=Sx[0]
        // (||A|gs>||^2 = 0.25) the t>0 values came back 4x too large,
        // recovering ED to ~1e-10 once multiplied by 0.25. quench_tdvp(),
        // quench_tdvp_gse() and quench_tebd() have always done this; these
        // two were the ones that did not. The same defect was found and
        // fixed on the Julia backend (mpsjulialive/tdvp.jl), see
        // docs/development.md.
        double norm0 = state_norm(psi);
        TimeEvolutionResult out;
        for (int it=0;it<nt;it++)
            {
            // Measure *before* evolving, so correlator[k] is C(k*dt),
            // matching the ts=[0,dt,...,(nt-1)*dt] grid timedependent.py
            // pairs it with -- see the "measure before evolving" comment
            // on evolution_dmrg_DC() there for why the old
            // evolve-then-measure order was a real (not cosmetic) bug.
            out.correlator.push_back(innerC(psi,A,psi));
            if (arnoldi)
                {
                // the step keeps the change of norm; scaled directly, since
                // MPS::normalize() fails below an absolute 1e-20
                psi = tdvp_arnoldi_step(H,psi,dt);
                restore_norm(psi,norm0);
                continue;
                }
            psi = tdvp_step(H,psi,dt);
            restore_norm(psi,norm0);
            }
        out.final_wf = psi;
        return out;
        }

    // GSE counterparts of quench_tdvp()/evolve_and_measure_tdvp() just
    // above: identical setup/measurement, but each per-step evolution is
    // one-site TDVP (tdvp_step(...,1)) preceded by a global_subspace_expand()
    // call for the first gse_sweeps steps -- the Yang-White scheme
    // (arXiv:2005.06104) that lets one-site TDVP's bond dimension keep up
    // with two-site TDVP's own SVD-driven growth. The driver loop stays in
    // C++ (like quench_tdvp/evolve_and_measure_tdvp) rather than in Python,
    // both for consistency with those and to avoid nt Python<->C++ round
    // trips for the (typically large) default nt.
    TimeEvolutionResult
    quench_tdvp_gse(std::vector<MOTerm> const& terms_h,
                     std::vector<MOTerm> const& terms_i,
                     std::vector<MOTerm> const& terms_j,
                     int nt, double dt, int gse_sweeps, int krylov_order,
                     double gse_cutoff)
        {
        if (!have_wf0_) gs_energy();
        SketchStream stream(*this); // one generator over the expansions
        auto H = mpo_from_terms(terms_h);
        auto args = Args("Cutoff",cutoff_,"MaxDim",maxm_);
        double EGS = innerC(wf0_,H,wf0_).real()/innerC(wf0_,wf0_).real();
        auto ampo = ampo_from_terms(terms_h);
        ampo += -EGS,"Id",1;
        auto Hshift = to_mpo_unit(ampo);
        auto A1 = mpo_from_terms(terms_i);
        auto A2 = mpo_from_terms(terms_j);
        auto psi1 = apply_mpo(A1,wf0_,args);
        auto psi2 = apply_mpo(A2,wf0_,args);
        double norm0 = state_norm(psi1);
        TimeEvolutionResult out;
        for (int it=0;it<nt;it++)
            {
            // Measure before evolving -- see the matching comment in
            // quench() above.
            out.correlator.push_back(innerC(psi2,psi1));
            if (it<gse_sweeps)
                psi1 = global_subspace_expand(Hshift,psi1,krylov_order,gse_cutoff,0);
            psi1 = tdvp_step(Hshift,psi1,dt,1);
            restore_norm(psi1,norm0);
            }
        out.final_wf = psi1;
        return out;
        }

    TimeEvolutionResult
    evolve_and_measure_tdvp_gse(std::vector<MOTerm> const& terms_h,
                                 std::vector<MOTerm> const& terms_op,
                                 MPS const& wf, int nt, double dt,
                                 int gse_sweeps, int krylov_order,
                                 double gse_cutoff, int hermitian=-1)
        {
        require_sites(wf,"evolve_and_measure_tdvp_gse");
        SketchStream stream(*this); // one generator over the expansions
        auto H = mpo_from_terms(terms_h);
        auto A = mpo_from_terms(terms_op);
        auto psi = wf;
        // Arnoldi local steps for a non-Hermitian H, as in
        // evolve_and_measure_tdvp() above
        bool arnoldi = hermitian!=1
                       && (hermitian==0 || !cbe::mpo_is_hermitian(H));
        // see evolve_and_measure_tdvp() above for why the input norm has
        // to be restored after every normalizing tdvp_step()
        double norm0 = state_norm(psi);
        // expanded with H-<H>: a constant in H hides the new directions
        auto K = H;
        if (gse_sweeps>0 && norm0>0)
            {
            auto ampo = ampo_from_terms(terms_h);
            ampo += -innerC(psi,H,psi)/(norm0*norm0),"Id",1;
            K = to_mpo_unit(ampo);
            }
        TimeEvolutionResult out;
        for (int it=0;it<nt;it++)
            {
            // Measure before evolving -- see the matching comment in
            // quench() above.
            out.correlator.push_back(innerC(psi,A,psi));
            if (it<gse_sweeps)
                psi = global_subspace_expand(K,psi,krylov_order,gse_cutoff,0);
            if (arnoldi)
                {
                cbe::tdvp_arnoldi_step_one_site(psi,H,dt,50);
                restore_norm(psi,norm0);
                continue;
                }
            psi = tdvp_step(H,psi,dt,1);
            restore_norm(psi,norm0);
            }
        out.final_wf = psi;
        return out;
        }

    // CBE counterparts of quench_tdvp()/evolve_and_measure_tdvp(): the same
    // setup and measurement, with each step one-site TDVP with controlled
    // bond expansion (cbe.h's tdvp_cbe_step), as pyitensor/chain.py's
    // quench_tdvp_cbe()/evolve_and_measure_tdvp_cbe(). The bond grows at
    // every step, up to maxm, unlike TDVP_GSE, which expands only during
    // its first tdvp_gse_sweeps steps. Dense indices only (cbe.h): in a
    // conserved sector the two-site step runs, and Python warns
    // (timedependent.check_tevol_method).
    MPS
    tdvp_cbe_step(MPO const& H, MPS psi, Cplx dt) const
        {
        require_sites(H,psi,"tdvp_cbe_step");
        if (has_sector_) return tdvp_step(H,psi,dt);
        cbe::tdvp_cbe_step(psi,H,dt,cutoff_,maxm_,cbe_delta_,50,true,
                           cbe::mpo_is_hermitian(H));
        return psi;
        }

    // One two-site TDVP step exp(-i*dt*H) whose local exponentials are
    // Arnoldi (cbe.h's tdvp_arnoldi_step), for a non-Hermitian MPO such as
    // a Lindbladian, where tdvp_step()'s Lanczos applyExp does not
    // converge. dt may be complex; the norm is not restored.
    MPS
    tdvp_arnoldi_step(MPO const& H, MPS psi, Cplx dt, int niter=50) const
        {
        require_sites(H,psi,"tdvp_arnoldi_step");
        cbe::tdvp_arnoldi_step(psi,H,dt,cutoff_,maxm_,niter);
        return psi;
        }

    TimeEvolutionResult
    quench_tdvp_cbe(std::vector<MOTerm> const& terms_h,
                    std::vector<MOTerm> const& terms_i,
                    std::vector<MOTerm> const& terms_j,
                    int nt, double dt)
        {
        if (has_sector_) return quench_tdvp(terms_h,terms_i,terms_j,nt,dt);
        if (!have_wf0_) gs_energy();
        auto H = mpo_from_terms(terms_h);
        auto args = Args("Cutoff",cutoff_,"MaxDim",maxm_);
        double EGS = innerC(wf0_,H,wf0_).real()/innerC(wf0_,wf0_).real();
        auto ampo = ampo_from_terms(terms_h);
        ampo += -EGS,"Id",1;
        auto Hshift = to_mpo_unit(ampo);
        auto A1 = mpo_from_terms(terms_i);
        auto A2 = mpo_from_terms(terms_j);
        auto psi1 = apply_mpo(A1,wf0_,args);
        auto psi2 = apply_mpo(A2,wf0_,args);
        double norm0 = state_norm(psi1);
        // once, not per step: Lanczos local steps for a Hermitian H,
        // Arnoldi otherwise, as pyitensor's quench_tdvp_cbe()
        bool herm = cbe::mpo_is_hermitian(Hshift);
        // the start rule of quench_tdvp() (start_takes_expansion)
        int nexpand = start_takes_expansion(terms_h,psi1,maxm_)
                    ? START_GSE_STEPS : 0;
        TimeEvolutionResult out;
        for (int it=0;it<nt;it++)
            {
            // measure before evolving, see quench_tdvp()
            out.correlator.push_back(innerC(psi2,psi1));
            if (it<nexpand) psi1 = expand_start(Hshift,psi1);
            cbe::tdvp_cbe_step(psi1,Hshift,dt,cutoff_,maxm_,cbe_delta_,50,true,
                               herm);
            restore_norm(psi1,norm0);
            }
        out.final_wf = psi1;
        return out;
        }

    TimeEvolutionResult
    evolve_and_measure_tdvp_cbe(std::vector<MOTerm> const& terms_h,
                                std::vector<MOTerm> const& terms_op,
                                MPS const& wf, int nt, double dt)
        {
        if (has_sector_) return evolve_and_measure_tdvp(terms_h,terms_op,wf,nt,dt);
        require_sites(wf,"evolve_and_measure_tdvp_cbe");
        auto H = mpo_from_terms(terms_h);
        auto A = mpo_from_terms(terms_op);
        auto psi = wf;
        // the SVD that trims each bond discards weight, so the input norm
        // is put back after every step (see evolve_and_measure_tdvp())
        double norm0 = state_norm(psi);
        bool herm = cbe::mpo_is_hermitian(H); // once, not per step
        // the start rule of quench_tdvp(), here as in pyitensor's copy,
        // which has to take it after the strip of its padding
        int nexpand = start_takes_expansion(terms_h,psi,maxm_)
                    ? START_GSE_STEPS : 0;
        // expanded with H-<H>: a constant in H hides the new directions
        auto K = H;
        if (nexpand>0 && norm0>0)
            {
            auto ampo = ampo_from_terms(terms_h);
            ampo += -innerC(psi,H,psi)/(norm0*norm0),"Id",1;
            K = to_mpo_unit(ampo);
            }
        TimeEvolutionResult out;
        for (int it=0;it<nt;it++)
            {
            out.correlator.push_back(innerC(psi,A,psi));
            if (it<nexpand) psi = expand_start(K,psi);
            cbe::tdvp_cbe_step(psi,H,dt,cutoff_,maxm_,cbe_delta_,50,true,
                               herm);
            restore_norm(psi,norm0);
            }
        out.final_wf = psi;
        return out;
        }

    // TEBD counterparts of quench()/quench_tdvp() above: same physics and
    // EGS-shift convention as quench_tdvp() (so results are directly
    // comparable to it and to the MPO-Taylor backup), but each per-step
    // evolution is a 2nd-order-Trotter TEBD step (tebd.h's
    // build_tebd_gates()/tebd_step(), gates built once up front from the
    // bare bond Hamiltonians and reused unchanged every step) instead of
    // TDVP's per-step Krylov exponentiation of an effective Hamiltonian --
    // only valid for a strictly nearest-neighbor terms_h
    // (bond_hamiltonians() throws ITError otherwise; see tebd.h's own
    // comment). Mirrors pyitensor/chain.py's Chain.quench_tebd() (the
    // pure-Python backend's own TEBD, which this file's terms_h/dt
    // conventions match exactly) -- kept as a near-duplicate of
    // quench_tdvp() rather than sharing a driver loop with it, for the
    // same reason quench_tdvp()/quench() themselves aren't unified: each
    // per-step evolution primitive has its own setup (tdvp_step() takes
    // an MPO, tebd_step() takes precomputed BondGates).
    TimeEvolutionResult
    quench_tebd(std::vector<MOTerm> const& terms_h,
                std::vector<MOTerm> const& terms_i,
                std::vector<MOTerm> const& terms_j,
                int nt, double dt)
        {
        reject_sector("quench_tebd"); // see tebd.h: its gate assembly is dense-only
        if (!have_wf0_) gs_energy();
        auto H = mpo_from_terms(terms_h);
        auto args = Args("Cutoff",cutoff_,"MaxDim",maxm_);
        double EGS = innerC(wf0_,H,wf0_).real()/innerC(wf0_,wf0_).real();
        auto terms_shifted = terms_h;
        MOTerm shift_term;
        shift_term.coef = Cplx(-EGS,0.0);
        shift_term.factors = {{"Id",1}};
        terms_shifted.push_back(shift_term);
        auto h_bonds = bond_hamiltonians(sites_,terms_shifted);
        auto gates = build_tebd_gates(sites_,h_bonds,dt);
        auto A1 = mpo_from_terms(terms_i);
        auto A2 = mpo_from_terms(terms_j);
        auto psi1 = apply_mpo(A1,wf0_,args);
        auto psi2 = apply_mpo(A2,wf0_,args);
        double norm0 = state_norm(psi1);
        TimeEvolutionResult out;
        for (int it=0;it<nt;it++)
            {
            // Measure before evolving -- see the matching comment in
            // quench() above.
            out.correlator.push_back(innerC(psi2,psi1));
            tebd_step(psi1,gates,cutoff_,maxm_);
            restore_norm(psi1,norm0);
            }
        out.final_wf = psi1;
        return out;
        }

    TimeEvolutionResult
    evolve_and_measure_tebd(std::vector<MOTerm> const& terms_h,
                             std::vector<MOTerm> const& terms_op,
                             MPS const& wf, int nt, double dt)
        {
        reject_sector("evolve_and_measure_tebd"); // see tebd.h: its gate assembly is dense-only
        require_sites(wf,"evolve_and_measure_tebd");
        auto h_bonds = bond_hamiltonians(sites_,terms_h);
        auto gates = build_tebd_gates(sites_,h_bonds,dt);
        auto A = mpo_from_terms(terms_op);
        auto psi = wf;
        // Restore the input norm after every step, as
        // evolve_and_measure_tdvp() above and the "python"/julia_live
        // copies of this loop do: the gates are unitary, so the norm each
        // SVD truncation removes is truncation error, and without this
        // every later <psi|A|psi> was scaled by the weight discarded so
        // far (<psi|psi> 0.970 by t=5 on a 12-site Neel quench at
        // maxm=8, 2026-09-26). Scaled directly rather than through
        // MPS::normalize(), which fails below an absolute 1e-20.
        double norm0 = state_norm(psi);
        TimeEvolutionResult out;
        for (int it=0;it<nt;it++)
            {
            // Measure before evolving -- see the matching comment in
            // quench() above.
            out.correlator.push_back(innerC(psi,A,psi));
            tebd_step(psi,gates,cutoff_,maxm_);
            restore_norm(psi,norm0);
            }
        out.final_wf = psi;
        return out;
        }

    // One step exp(dt*H) of two-site TDVP (TDVP/tdvp.h), given an
    // already-built MPO H (e.g. from build_operator()) and MPS psi --
    // exposed publicly (moved here from a private helper of the same
    // name used only by quench_tdvp()/evolve_and_measure_tdvp() above)
    // so a caller can drive the evolution one variable-sized step at a
    // time, unlike those two methods, which loop internally over a fixed
    // number of equal, real dt steps and thus can't be reused for a
    // per-step-varying complex time increment (see tdz.py's "TDZ"
    // dynamical-correlator submode, which needs exactly that: the
    // per-step contour increment dz_k = exp(-i*alpha0*f(t_k))*dt varies
    // with t_k). dt may be any complex number: TDVP/README.md documents
    // its own "t" argument (here dt, since tdvp()'s own convention is
    // U=exp(t*H)) as "real, imaginary, or complex" -- real time
    // evolution (dt purely imaginary here, by this method's own
    // -i*dt convention) and complex time evolution (TDZ) share this same
    // code path unchanged, nothing backend-specific needed for either.
    // One Sweeps(1) TDVP "sweep" is a left-to-right pass with a dt/2 step
    // followed by a right-to-left pass with another dt/2 step, i.e.
    // exactly one full step of size dt -- matching how
    // quench()/evolve_and_measure() apply their evoloperator() MPO once
    // per iteration. niter=50 bounds the Lanczos iterations used to
    // solve each local effective TDVP equation (tdvp.h's "MaxIter"); not
    // exposed as a knob since neither the MPO-Taylor path this replaces
    // has an equivalent one. num_center selects one-site (1) or two-site
    // (2, the default -- matches every existing caller, which all predate
    // this parameter) TDVP; "Truncate" follows TDVP/README.md's own
    // stated per-NumCenter default (off for one-site, on for two-site)
    // since one-site TDVP conserves bond dimension exactly and truncating
    // it would only ever shrink it, never grow it -- growth for one-site
    // comes from global_subspace_expand() below instead.
    // niter=50 matches every pre-existing caller (none passed anything
    // else); metts_vev() below is the first caller that needs a
    // different value, hence the added (default-preserving) parameter
    // rather than a second near-duplicate method.
    MPS
    tdvp_step(MPO const& H, MPS psi, Cplx dt, int num_center=2, int niter=50,
              int normalize=-1) const
        {
        require_sites(H,psi,"tdvp_step");
        Cplx t = Cplx(0.0,-1.0)*dt;
        auto sweeps = Sweeps(1);
        sweeps.maxdim() = maxm_;
        sweeps.cutoff() = cutoff_;
        sweeps.niter() = niter;
        // DoNormalize is set from dt, not hardcoded true, and that
        // distinction is the whole of the fix for the 2026-09 audit's
        // finding #7. exp(-i*H*dt) preserves the norm only for REAL dt;
        // for any dt with an imaginary part (imaginary time, and the
        // complex-time contour tdz.py's "TDZ" submode walks) the decay
        // of ||psi|| IS the physics, and forcing unit norm after every
        // step deletes it. Measured through the public API before this:
        // v3's TDZ spectral function integrated to 0.3407 against an
        // exact sum rule of 0.25 (36% too much weight, peak 2.8x too
        // high) while itensor_version="python" -- whose _tdvp_step_fn
        // never normalized -- gave 0.2495; v3 with tevol_method="MPO",
        // which routes around this method entirely, also gave 0.2495 on
        // the same chain, which is what pinned the cause here rather
        // than in tdz.py's reconstruction.
        //
        // The 2026-08 audit (finding #9's "Where a fix goes") explicitly
        // advised against touching this flag, "since tdz.py's
        // complex-time path and metts_vev depend on its current
        // semantics". That is exactly backwards for the tdz.py half --
        // the complex-time path is the one thing forced normalization
        // cannot survive -- and a no-op for the metts_vev half: both
        // imaginary-time call sites below already follow every step with
        // their own explicit `phi /= sqrt(innerC(phi,phi).real())`, so
        // they are unaffected by which way this flag goes (and are now
        // safe from underflow over long beta besides).
        //
        // Real-time callers are likewise unaffected: quench_tdvp(),
        // evolve_and_measure_tdvp() and their _gse siblings all pass a
        // real dt and then restore the input norm themselves
        // (psi.normalize(); psi *= norm0), which under norm-preserving
        // evolution is what this flag was doing for them anyway -- their
        // restore now also absorbs the small truncation drift that
        // forced normalization used to mask.
        //
        // A real dt preserves the norm only for a Hermitian H. A caller
        // that evolves under a non-Hermitian H and needs the norm change
        // (the biorthogonal evolution, biorthogonalevolution.py, whose
        // certificate is the conserved <L|R>) passes normalize=0; -1 is
        // the rule above, 1 always normalizes.
        bool norm_preserving = (normalize < 0) ? (dt.imag() == 0.0)
                                               : (normalize != 0);
        double nrm = state_norm(psi);
        if (nrm==0) return psi; // a zero state stays zero
        double up = unit_state_scale(nrm);
        if (up!=1.0) { psi.position(1); psi *= up; }
        fastlocal::tdvp(psi,H,0.0,t,sweeps,{"Quiet",!verbose_,"Silent",!verbose_,
                              "NumCenter",num_center,
                              "Truncate",num_center==2,
                              "DoNormalize",norm_preserving});
        if (up!=1.0 && !norm_preserving) psi *= 1.0/up;
        return psi;
        }

    // One factor of an implicit imaginary-time step, the port of
    // pyitensor/implicit.py's implicit_factor (arXiv:2606.02930, the
    // implicit trapezoid rule and the factors of the Gauss-Legendre
    // rule):
    //
    //   x = (1 + beta(H - shift))^-1 (1 - beta(H - shift)) psi,
    //
    // by two-site sweeps over x, x starting as psi. At bond (i,i+1) the
    // two-site tensor theta solves the Galerkin-projected system
    //   (1 - beta shift) theta + beta H_eff theta
    //       = (1 + beta shift) P[psi] - beta P[H psi],
    // with H_eff from the <x|H|x> environments (LM/RM), P[psi] from the
    // overlap environments <x|psi> (Lo/Ro, as ddmrg_correction_vector's)
    // and P[H psi] from the mixed environments <x|H|psi> (LX/RX), so
    // neither an MPO for 1 + beta(H - shift) nor the right-hand side as an
    // MPS is ever built and compressed. The local system is not Hermitian
    // for a complex beta, so it is solved by gmres_local (restart every
    // krylov products, at most maxiter, relative tolerance tol), as
    // pyitensor/implicit.py solves it. ITensor's own gmres() takes the
    // Arnoldi coefficient as <w|v_k> where Gram-Schmidt needs <v_k|w>
    // (iterativesolvers.h, gmres_details::dot), so on a complex local
    // problem its Krylov basis is not orthogonal: on the 12-site PT chain
    // it took 15 to 17% more products than gmres_local, and the worst
    // local residual at the cap was 4e-6 to 1e-5 against 3e-7 to 5e-6.
    // The split back into two sites is the only truncation, at the
    // chain's cutoff_/maxm_. Returns x with its centre on site 1, not normalized.
    // H is the session's H_ for implicit_step and any MPO on this chain's
    // sites for implicit_step_with (the non-Hermitian levels' H^dagger).
    MPS
    implicit_factor(MPS const& psi, MPO const& H, Cplx beta, double shift,
                    int nsweeps, double tol, int krylov, int maxiter) const
        {
        Cplx a0 = 1.0 - beta*shift, b0 = 1.0 + beta*shift;
        MPS x = psi;
        int n = length(x);
        x.position(1,{"Cutoff",-1.0,"MaxDim",std::max(maxm_,maxLinkDim(x))});
        auto sargs = Args("Cutoff",cutoff_,"MaxDim",maxm_);
        std::vector<ITensor> LM(n+2), RM(n+2), LX(n+2), RX(n+2), Lo(n+2), Ro(n+2);
        auto envM = [&](std::vector<ITensor>& E, int i, int prev)
            {
            ITensor T = E[prev] ? E[prev]*x.A(i) : x.A(i);
            T *= H.A(i);
            T *= dag(prime(x.A(i)));
            E[i] = T;
            };
        auto envX = [&](std::vector<ITensor>& E, int i, int prev)
            {
            ITensor T = E[prev] ? E[prev]*psi.A(i) : psi.A(i);
            T *= H.A(i);
            T *= dag(prime(x.A(i)));
            E[i] = T;
            };
        auto envO = [&](std::vector<ITensor>& E, int i, int prev)
            {
            ITensor bra = dag(x.A(i));
            for (auto const& I : inds(bra))
                if (hasTags(I,"Link")) bra = prime(bra,I);
            ITensor T = E[prev] ? E[prev]*psi.A(i) : psi.A(i);
            T *= bra;
            E[i] = T;
            };
        auto local = [&](int i, bool right)
            {
            ITensor theta = x.A(i)*x.A(i+1);
            auto mv = [&,i](ITensor const& v)
                {
                ITensor w = v;
                if (LM[i-1]) w *= LM[i-1];
                w *= H.A(i);
                w *= H.A(i+1);
                if (RM[i+2]) w *= RM[i+2];
                w.noPrime();
                return a0*v + beta*w;
                };
            ITensor hpsi = psi.A(i)*psi.A(i+1);
            if (LX[i-1]) hpsi *= LX[i-1];
            hpsi *= H.A(i);
            hpsi *= H.A(i+1);
            if (RX[i+2]) hpsi *= RX[i+2];
            hpsi.noPrime();
            ITensor ov = psi.A(i)*psi.A(i+1);
            if (Lo[i-1]) ov *= Lo[i-1];
            if (Ro[i+2]) ov *= Ro[i+2];
            ov.mapPrime(1,0);
            ITensor rhs = b0*ov - beta*hpsi;
            if (norm(rhs)==0.0) theta = 0.0*theta;
            else theta = std::get<0>(gmres_local(mv,rhs,theta,tol,krylov,
                                                 maxiter));
            if (right)
                {
                auto li = commonInds(theta,x.A(i));
                auto [U,S,V] = svd(theta,li,sargs);
                x.ref(i) = U;
                x.ref(i+1) = S*V;
                }
            else
                {
                auto li = commonInds(theta,x.A(i+1));
                auto [U,S,V] = svd(theta,li,sargs);
                x.ref(i+1) = U;
                x.ref(i) = V*S;
                }
            };
        for (int sw=0;sw<nsweeps;++sw)
            {
            for (int i=n;i>=3;--i) { envM(RM,i,i+1); envX(RX,i,i+1); envO(Ro,i,i+1); }
            for (int i=1;i<n;++i)
                {
                local(i,true);
                if (i<n-1) { envM(LM,i,i-1); envX(LX,i,i-1); envO(Lo,i,i-1); }
                }
            for (int i=n-1;i>=1;--i)
                {
                local(i,false);
                if (i>1) { envM(RM,i+1,i+2); envX(RX,i+1,i+2); envO(Ro,i+1,i+2); }
                }
            }
        x.leftLim(0);
        x.rightLim(2);
        return x;
        }

    // One implicit imaginary-time step, pyitensor/implicit.py's
    // implicit_step: the factors of `betas` in turn, then the state
    // normalized. shift_energy takes the shift from <psi|H|psi>/<psi|psi>
    // of the input state instead of `shift`.
    MPS
    implicit_step(MPS const& psi, std::vector<Cplx> const& betas,
                  double shift, bool shift_energy, int nsweeps, double tol,
                  int krylov, int maxiter) const
        {
        if (!have_H_) throw std::runtime_error("Chain::implicit_step called before set_hamiltonian");
        return implicit_step_with(H_,psi,betas,shift,shift_energy,nsweeps,
                                  tol,krylov,maxiter);
        }

    // implicit_step under a given MPO H on this chain's sites instead of
    // the session's own: nhlevels.py steps the left state under H^dagger
    // (built with build_operator) as pyitensor/implicit.py's implicit_step
    // takes any H. H need not be Hermitian: the local systems are GMRES
    // solves, and the shift is the real part of <psi|H|psi>/<psi|psi>. In a
    // conserved sector the QN blocks of psi and H hold the charge.
    MPS
    implicit_step_with(MPO const& H, MPS const& psi,
                       std::vector<Cplx> const& betas, double shift,
                       bool shift_energy, int nsweeps, double tol,
                       int krylov, int maxiter) const
        {
        if (length(psi)<3) throw std::invalid_argument("Chain::implicit_step needs at least 3 sites");
        if (nsweeps<1 || krylov<1 || maxiter<1)
            throw std::invalid_argument("Chain::implicit_step: nsweeps, krylov and maxiter must be >= 1");
        if (shift_energy)
            shift = innerC(psi,H,psi).real()/innerC(psi,psi).real();
        MPS x = psi;
        for (auto const& b : betas)
            x = implicit_factor(x,H,b,shift,nsweeps,tol,krylov,maxiter);
        double nrm = std::sqrt(innerC(x,x).real());
        if (!(nrm>0.0)) throw std::runtime_error("Chain::implicit_step: the state vanished");
        x /= nrm;
        return x;
        }

    // The states after the last `keep` implicit steps with the
    // coefficients betas under H, one half-sweep per step, the port of
    // pyitensor/implicitevol.py: (1 + b(H-s))^-1 (1 - b(H-s)) with s the
    // complex energy <H> of the state before the step, or with
    // use_shift the resolvent (1 + b(H-shift))^-1 alone. The direction of
    // the sweep alternates. The start of x is psi, so ahead of the sweep
    // <x|H|psi> is the environment <psi|H|psi> that the step before left
    // behind it, and <x|psi> is the identity: only the environments behind
    // the sweep are built. In a conserved sector the QN blocks of the
    // state and of H hold the charge.
    std::vector<MPS>
    implicit_evolve_with(MPO const& H, MPS const& wf,
                         std::vector<Cplx> const& betas, int keep,
                         bool use_shift, Cplx shift, double tol, int krylov,
                         int maxiter) const
        {
        int n = length(wf);
        if (n<3) throw std::invalid_argument("Chain::implicit_evolve_with needs at least 3 sites");
        if (krylov<1 || maxiter<1)
            throw std::invalid_argument("Chain::implicit_evolve_with: krylov and maxiter must be >= 1");
        MPS x = wf;
        x.position(1,{"Cutoff",-1.0,"MaxDim",std::max(maxm_,maxLinkDim(x))});
        auto sargs = Args("Cutoff",cutoff_,"MaxDim",maxm_);
        auto grow = [&](ITensor const& E, ITensor const& ket, int i, ITensor const& bra)
            {
            ITensor T = E ? E*ket : ket;
            T *= H.A(i);
            T *= bra;
            return T;
            };
        // E[i]: <x|H|x> over the sites on the outer side of the bond next
        // to i, valid ahead of the sweep; the sweep leaves the ones behind
        std::vector<ITensor> E(n+2);
        for (int i=n;i>=3;--i) E[i] = grow(E[i+1],x.A(i),i,dag(prime(x.A(i))));
        std::vector<MPS> out;
        int nb = betas.size();
        for (int k=0;k<nb;++k)
            {
            bool right = (k%2==0);
            int s = right ? 1 : -1;
            MPS psi = x;
            std::vector<ITensor> B(n+2);
            ITensor BM, BO;
            Cplx a0 = 0.0, c0 = betas[k], b0 = 1.0, d0 = 0.0;
            double bn = 0.0;
            // i is the site behind, j = i+s the one ahead
            for (int i=(right ? 1 : n); right ? i<n : i>1; i+=s)
                {
                int j = i+s;
                bool first = (i==(right ? 1 : n));
                auto heff = [&,i,j](ITensor const& v, ITensor const& back)
                    {
                    ITensor w = back ? back*v : v;
                    w *= H.A(i);
                    w *= H.A(j);
                    if (j+s>=1 && j+s<=n) w *= E[j+s];
                    w.noPrime();
                    return w;
                    };
                ITensor theta = x.A(i)*x.A(j);
                ITensor r;
                if (first)
                    {
                    ITensor h = heff(theta,ITensor());
                    if (use_shift) a0 = 1.0 - c0*shift;
                    else
                        {
                        Cplx e = eltC(dag(theta)*h)/eltC(dag(theta)*theta);
                        a0 = 1.0 - c0*e; b0 = 1.0 + c0*e; d0 = -c0;
                        }
                    ITensor ax = a0*theta + c0*h;
                    r = b0*theta;
                    if (d0!=Cplx(0.0)) r += d0*h;
                    bn = norm(r);
                    if (use_shift)
                        {
                        // the solution has not the norm of psi: the
                        // multiple of psi that solves best is the start
                        Cplx f = eltC(dag(ax)*r)/eltC(dag(ax)*ax);
                        theta *= f; ax *= f;
                        }
                    r -= ax;
                    }
                else
                    {
                    ITensor old = psi.A(i)*psi.A(j);
                    ITensor ov = BO*old;
                    ov.mapPrime(1,0);
                    r = b0*ov - a0*theta - c0*heff(theta,B[i-s]);
                    if (d0!=Cplx(0.0)) r += d0*heff(old,BM);
                    }
                auto mv = [&,i](ITensor const& v)
                    { return a0*v + c0*heff(v,B[i-s]); };
                theta = gmres_from(mv,theta,r,bn,tol,krylov,maxiter);
                auto [U,S,V] = svd(theta,commonInds(theta,x.A(i)),sargs);
                x.ref(i) = U;
                x.ref(j) = S*V;
                ITensor bra = dag(prime(U));
                B[i] = grow(first ? ITensor() : B[i-s],U,i,bra);
                if (d0!=Cplx(0.0)) BM = grow(BM,psi.A(i),i,bra);
                ITensor lbra = dag(U);
                for (auto const& I : inds(lbra))
                    if (hasTags(I,"Link")) lbra = prime(lbra,I);
                BO = BO ? BO*psi.A(i) : psi.A(i);
                BO *= lbra;
                }
            int c = right ? n : 1;
            double nrm = norm(x.A(c));
            if (!(nrm>0.0)) throw std::runtime_error("Chain::implicit_evolve_with: the state vanished");
            x.ref(c) /= nrm;
            x.leftLim(c-1);
            x.rightLim(c+1);
            E = B;
            if (k>=nb-keep) out.push_back(x);
            }
        return out;
        }

    // One imaginary-time TDVP step of a METTS sample, up to its norm, which
    // the caller normalizes away. applyExp() stops at an absolute error of
    // 1E-10 in the norm of its result, about e^{-tau E}, so with a large
    // positive energy E in H_ its first iteration already passes and the
    // state does not move. Once |dt|*|E| is above 1 the step is therefore
    // taken under H_ - E, the number added to every local product, with E
    // the energy of the state; the norm of the result is then 1 or more.
    // pyitensor/metts.py's _step_shift has the same rule.
    MPS
    metts_tdvp_step(MPS phi, Cplx dt, int niter) const
        {
        double E = innerC(phi,H_,phi).real()/innerC(phi,phi).real();
        if (!(std::abs(dt)*std::abs(E)>1.0)) return tdvp_step(H_,phi,dt,2,niter);
        Cplx t = Cplx(0.0,-1.0)*dt;
        auto sweeps = Sweeps(1);
        sweeps.maxdim() = maxm_;
        sweeps.cutoff() = cutoff_;
        sweeps.niter() = niter;
        fastlocal::tdvp(phi,H_,-E,t,sweeps,{"Quiet",!verbose_,"Silent",!verbose_,
                                "NumCenter",2,"Truncate",true,
                                "DoNormalize",false});
        return phi;
        }

    // How the METTS loops below evolve a product state by beta/2, see
    // ImplicitPlan above the class. gse_order>1 enlarges the bonds before
    // each of the first two steps by a global subspace expansion of that
    // Krylov order, which leaves the state unchanged: the two-site update
    // of TDVP, or of the implicit route, sees a term of H only through
    // the two sites it updates, so on a product state a term reaching
    // beyond two neighbours (S_0.S_2, the closing bond of a ring) acts as
    // a mean field and never opens the bonds it crosses. METTS was 18.7%
    // too high on a spin-1 star and 1.4 to 2.2% on Heisenberg rings of 4
    // to 8 sites (2026-12-10 audit). One expansion left 1.3e-3 (TDVP) and
    // 2.7e-2 (implicit) on the spin-1 star, two leave 1e-5 and 2.4e-4;
    // pyitensor/metts.py's imaginary_time_evolve (GSE_STEPS) does the same.
    // The expansion takes the cutoff 1E-8 of TDVP_GSE (GSE_CUTOFF there),
    // not cutoff_: at 1E-12 addBasis() kept directions of rounding size at
    // the ends of the chain, where a bond already holds the whole space,
    // and the second expansion changed the state (fidelity 0.95, <H> of
    // the spin-1 star 1.6e-3 low). Those directions are the noise that
    // gse_add_basis now drops by its floor and certifies away; the 1E-8
    // stays, the cutoff the measurements above were taken at.
    // The Krylov vectors are those of H_ - E, with E the energy of the
    // state, under the rule of metts_tdvp_step: H phi = E phi + (H-E) phi,
    // and the relative cutoff on H phi drops the second part, which holds
    // every new direction, once its weight (Delta H/E)^2 is below 1E-8.
    static constexpr int METTS_GSE_STEPS = 2;

    MPS
    metts_expand(MPS const& x, Cplx dt, int gse_order, int maxdim) const
        {
        double const gse_cutoff = 1E-8;
        double E = innerC(x,H_,x).real()/innerC(x,x).real();
        if (!(std::abs(dt)*std::abs(E)>1.0))
            return global_subspace_expand(H_,x,gse_order,gse_cutoff,maxdim);
        // not ITensor's sum(), which loses the couplings next to a large
        // constant of H (see sum_mpo)
        MPO HmE = sum_mpo(H_,(-E)*MPO(sites_));
        return global_subspace_expand(HmE,x,gse_order,gse_cutoff,maxdim);
        }

    // The same before a real-time step, where some bond of x is below full.
    // An expansion that throws is skipped and counted, as in expand_start.
    MPS
    metts_expand_real_time(MPS const& x, Cplx dt, int gse_order) const
        {
        if (!bonds_below_full(x,maxm_)) return x;
        try
            {
            return metts_expand(x,dt,gse_order,maxm_);
            }
        catch (std::exception const&)
            {
            ++gse_rejections_;
            return x;
            }
        }

    MPS
    metts_imaginary_evolve(MPS phi, int nsteps, Cplx dt, int niter,
                           ImplicitPlan const& plan, int gse_order) const
        {
        int const nexpand = gse_order>1 ? METTS_GSE_STEPS : 0;
        if (plan.steps.empty())
            {
            for (int s=0; s<nsteps; ++s)
                {
                if (s<nexpand) phi = metts_expand(phi,dt,gse_order,0);
                phi = metts_tdvp_step(phi,dt,niter);
                phi /= sqrt(innerC(phi,phi).real());
                }
            return phi;
            }
        int k = 0;
        for (auto const& betas : plan.steps)
            {
            if (k++<nexpand) phi = metts_expand(phi,dt,gse_order,0);
            phi = implicit_step(phi,betas,plan.shift,plan.shift_energy,
                                plan.nsweeps,plan.tol,plan.krylov,plan.maxiter);
            }
        return phi;
        }

    // One METTS sample: wf evolved by exp(-H/(2T)) and normalized, as the
    // loops below evolve each collapsed product state. The audit tests
    // build the METTS Markov chain from it with no sampling noise
    // (tests/test_audit_2026_12_10_metts.py), and vevtk/mettssector.py the
    // Markov chain of a conserved sector, whose collapse is made there.
    MPS
    metts_evolve(MPS const& wf, double T, double dbeta_half_step, int niter,
                 ImplicitPlan const& plan, int gse_order) const
        {
        if (!have_H_) throw std::runtime_error("Chain::metts_evolve called before set_hamiltonian");
        if (!(T>0)) throw std::invalid_argument("Chain::metts_evolve: T must be > 0");
        if (!(dbeta_half_step>0)) throw std::invalid_argument("Chain::metts_evolve: dbeta_half_step must be > 0");
        double beta_half = 1.0/(2.0*T);
        int nsteps = std::max(1,(int)std::ceil(beta_half/dbeta_half_step));
        Cplx dt = Cplx(0.0,-1.0)*(beta_half/double(nsteps));
        return metts_imaginary_evolve(wf,nsteps,dt,niter,plan,gse_order);
        }

    // METTS (Minimally Entangled Typical Thermal States; E.M. Stoudenmire
    // and S.R. White, arXiv:1002.1305) -- a direct port of
    // pyitensor/metts.py's algorithm onto real ITensor v3 (see that
    // module's own docstring for the full derivation this only summarizes
    // here). Samples a Markov chain of classical product states (CPS):
    // each is imaginary-time evolved by beta/2 via tdvp_step() above
    // (dt=Cplx(0,-1)*step -- that method's own -i*dt convention already
    // makes a purely real dt give genuine decay rather than rotation, so
    // no new evolution primitive is needed here), then collapsed back
    // down to a new CPS by collapse_to_cps() (private, below) using
    // diagHermitian() for the per-site basis rotation, alternating the
    // collapse basis through basis_ops from one sample to the next for
    // ergodicity (paper, Sec. 3.3). A plain sample average of
    // <phi|A|phi> over the resulting chain converges to the true thermal
    // average, because this specific Markov chain's stationary
    // distribution already carries the correct Boltzmann weight -- no
    // importance reweighting needed (paper, Eq. (3)-(5)).
    //
    // Returns (means, stderrs), one entry per op in terms_ops: stderrs[k]
    // is a naive i.i.d. estimate over the nsamples retained samples (after
    // nwarmup discarded equilibration steps), so -- since consecutive
    // METTS samples are Markov-correlated -- it's likely optimistic unless
    // dbeta_half_step/nwarmup are generous enough that samples actually
    // decorrelate. All ops in terms_ops are measured on the same sampled
    // Markov chain of METTS states -- the (nwarmup+nsamples) imaginary-
    // time evolutions below are the expensive part, so sharing them across
    // every requested op (rather than resampling once per op) is the
    // whole point of taking a list here instead of a single op (mirrors
    // pyitensor/metts.py's metts_thermal_average, which already worked
    // this way). Operators of one-site and two-site terms are read off one
    // sweep over each sample (metts_local_sweep) where that is cheaper.
    std::pair<std::vector<Cplx>,std::vector<double>>
    metts_vev(std::vector<std::vector<MOTerm>> const& terms_ops, double T, int nsamples,
              int nwarmup, double dbeta_half_step,
              std::vector<std::string> const& basis_ops,
              unsigned long seed, int niter=30,
              ImplicitPlan const& plan=ImplicitPlan(), int gse_order=3) const
        {
        reject_sector("metts_vev");
        if (!have_H_) throw std::runtime_error("Chain::metts_vev called before set_hamiltonian");
        if (T<=0) throw std::invalid_argument("Chain::metts_vev: T must be > 0");
        if (basis_ops.empty()) throw std::invalid_argument("Chain::metts_vev: basis_ops must be non-empty");
        if (nsamples<1) throw std::invalid_argument("Chain::metts_vev: nsamples must be >= 1");
        if (terms_ops.empty()) throw std::invalid_argument("Chain::metts_vev: terms_ops must be non-empty");
        int nops = (int)terms_ops.size();
        MettsLocalSweep const sweep = metts_local_sweep(terms_ops);
        std::vector<MPO> ops(nops); // empty where the sweep measures it
        for (int k=0; k<nops; ++k)
            if (!sweep.served[k]) ops[k] = mpo_from_terms(terms_ops[k]);
        double beta_half = 1.0/(2.0*T);
        int nsteps = std::max(1,(int)std::ceil(beta_half/dbeta_half_step));
        Cplx dt = Cplx(0.0,-1.0)*(beta_half/double(nsteps));

        std::mt19937_64 rng(seed);
        int nbasis = (int)basis_ops.size();
        auto eigcache = metts_build_eigcache(basis_ops);
        MPS cps = random_cps(basis_ops[0],rng,eigcache);

        std::vector<std::vector<Cplx>> samples(nops);
        for (auto& s : samples) s.reserve(nsamples);
        int total_iters = nwarmup+nsamples;
        for (int it=0; it<total_iters; ++it)
            {
            MPS phi = metts_imaginary_evolve(cps,nsteps,dt,niter,plan,gse_order);
            if (it>=nwarmup)
                {
                auto const local = metts_measure_local(sweep,phi);
                for (int k=0; k<nops; ++k)
                    samples[k].push_back(sweep.served[k]
                            ? local[k] : innerC(phi,ops[k],phi));
                }
            cps = collapse_to_cps(phi,basis_ops[it % nbasis],rng,eigcache);
            }

        // nwarmup>=total_iters (e.g. nwarmup alone consuming every
        // iteration) would otherwise leave samples empty and divide by
        // zero below -- not reachable through the Python-facing default
        // kwargs, but not guarded against a caller passing an oversized
        // nwarmup either, so check explicitly rather than silently
        // returning NaN.
        if (samples[0].empty())
            throw std::invalid_argument("Chain::metts_vev: no samples were retained (nwarmup >= nwarmup+nsamples?)");
        std::vector<Cplx> means(nops,Cplx(0.0,0.0));
        std::vector<double> stderrs(nops,0.0);
        for (int k=0; k<nops; ++k)
            {
            Cplx mean = 0;
            for (auto& v : samples[k]) mean += v;
            mean /= double(samples[k].size());
            double var = 0.0;
            for (auto& v : samples[k])
                {
                double d = std::abs(v-mean);
                var += d*d;
                }
            double stderr_ = samples[k].size()>1
                ? std::sqrt(var/double(samples[k].size()-1)/double(samples[k].size())) : 0.0;
            means[k] = mean;
            stderrs[k] = stderr_;
            }
        return {means,stderrs};
        }

    // cutoff_ and maxm_ at other values until the end of the scope
    struct TruncationScope
        {
        Chain& chain;
        double cutoff;
        int maxm;
        TruncationScope(Chain& c, double cut, int m)
          : chain(c), cutoff(c.cutoff_), maxm(c.maxm_)
            { c.cutoff_ = cut; c.maxm_ = m; }
        ~TruncationScope() { chain.cutoff_ = cutoff; chain.maxm_ = maxm; }
        TruncationScope(TruncationScope const&) = delete;
        TruncationScope& operator=(TruncationScope const&) = delete;
        };

    // Dynamical METTS (real-time finite-T correlators), arXiv:2405.18484
    // (Wang, McClarty, Dankova, Honecker & Wietek, "Spectroscopy and
    // complex-time correlations using minimally entangled typical thermal
    // states"), Sec. II / Algorithm 1 -- a direct port of
    // pyitensor/metts.py's metts_dynamical_correlator() onto real ITensor
    // v3, following the exact same METTS Markov chain metts_vev() above
    // does (imaginary-time tdvp_step + collapse_to_cps), generalized from
    // the static <A>_beta average to the two-time correlator
    // C_AB(t) = <A(t)B>_beta = <e^{iHt} A e^{-iHt} B>_beta: for every
    // retained sample |phi>, set |v(0)>=B|phi>, |w(0)>=|phi>, measure
    // C(t_k)=<w(t_k)|A|v(t_k)>, then real-time-evolve both |v> and |w>
    // independently under H_ via tdvp_step (dt real here -- that
    // method's own -i*dt convention already makes a purely real dt give
    // genuine rotation, i.e. real time, exactly as quench_tdvp() above
    // already relies on). A plain sample average over every retained
    // METTS sample converges to C_AB(t), for the same reason
    // metts_vev()'s own plain average converges to <A>_beta -- see that
    // method's comment above.
    //
    // With gse_order>1 the first METTS_GSE_STEPS steps in real time take
    // the expansion of the imaginary-time leg, on both states: where every
    // term that moves the excitation of B|phi> skips a site, the two-site
    // step never moves it off the site of B.
    //
    // Returns (means,stderrs), each a length-nt array over
    // t=0,dt,...,(nt-1)*dt -- same (means,stderrs) convention as
    // metts_vev() above, just array-valued per time step instead of
    // per-operator; the ts array itself is left for the Python-facing
    // wrapper to construct from (nt,dt), same as
    // pyitensor.chain.Chain.metts_dynamical_correlator's own split.
    std::pair<std::vector<Cplx>,std::vector<double>>
    metts_dynamical_correlator(std::vector<MOTerm> const& terms_a,
              std::vector<MOTerm> const& terms_b,
              double T, int nt, double dt, int nsamples,
              int nwarmup, double dbeta_half_step,
              std::vector<std::string> const& basis_ops,
              unsigned long seed, int niter=30, int tdvp_niter=50,
              ImplicitPlan const& plan=ImplicitPlan(), int gse_order=3,
              double tdvp_cutoff=-1.0, int tdvp_maxdim=0)
        {
        reject_sector("metts_dynamical_correlator");
        if (!have_H_) throw std::runtime_error("Chain::metts_dynamical_correlator called before set_hamiltonian");
        if (T<=0) throw std::invalid_argument("Chain::metts_dynamical_correlator: T must be > 0");
        if (basis_ops.empty()) throw std::invalid_argument("Chain::metts_dynamical_correlator: basis_ops must be non-empty");
        if (nsamples<1) throw std::invalid_argument("Chain::metts_dynamical_correlator: nsamples must be >= 1");
        if (nt<1) throw std::invalid_argument("Chain::metts_dynamical_correlator: nt must be >= 1");

        auto A = mpo_from_terms(terms_a);
        auto B = mpo_from_terms(terms_b);
        double beta_half = 1.0/(2.0*T);
        int nsteps = std::max(1,(int)std::ceil(beta_half/dbeta_half_step));
        Cplx dtau = Cplx(0.0,-1.0)*(beta_half/double(nsteps));
        Cplx dtr = Cplx(dt,0.0); // real time step, tdvp_step's own -i*dt convention

        std::mt19937_64 rng(seed);
        int nbasis = (int)basis_ops.size();
        auto eigcache = metts_build_eigcache(basis_ops);
        MPS cps = random_cps(basis_ops[0],rng,eigcache);
        // the truncation of the real-time leg, that of the chain unless given
        double rt_cutoff = tdvp_cutoff<0.0 ? cutoff_ : tdvp_cutoff;
        int rt_maxm = tdvp_maxdim<1 ? maxm_ : tdvp_maxdim;
        auto args = Args("Cutoff",rt_cutoff,"MaxDim",rt_maxm);

        double bnorm2 = cbe::mpo_frobenius2(B); // Tr(B^dagger B)/Tr(1)
        for (int j=1; j<=length(B); ++j) bnorm2 /= double(dim(sites_.si(j)));

        std::vector<std::vector<Cplx>> samples(nt); // samples[k] over retained METTS samples
        for (auto& s : samples) s.reserve(nsamples);

        int total_iters = nwarmup+nsamples;
        for (int it=0; it<total_iters; ++it)
            {
            MPS phi = metts_imaginary_evolve(cps,nsteps,dtau,niter,plan,gse_order);
            // A sample that B annihilates (S+ on the polarized state)
            // contributes zero at every time. The zero state has no density
            // matrix to truncate and no Krylov vector, so it is not evolved.
            // ||B phi||^2 is the exact contraction, and zero means rounding
            // against the mean of ||B x||^2 over the product states, so a
            // small B is not mistaken for it.
            if (it>=nwarmup && !(innerC(B,phi,B,phi).real()>1E-28*bnorm2))
                {
                for (int k=0; k<nt; ++k) samples[k].push_back(Cplx(0.0,0.0));
                }
            else if (it>=nwarmup)
                {
                TruncationScope scope(*this,rt_cutoff,rt_maxm);
                MPS v = apply_mpo(B,phi,args);
                // |v(t)> has the constant norm ||B phi||, generically not 1
                // (the paper's text after its Eq. auxstatewi), and
                // tdvp_step() at a real dt returns a normalized state. So v
                // is evolved at unit norm and its norm multiplies the
                // measurement. It must not enter the step: applyExp() stops
                // at an absolute error of 1E-10, so a B in small units would
                // end the first local step early.
                double normv0 = std::sqrt(innerC(v,v).real());
                v /= normv0;
                MPS w = phi;
                int const nexpand = gse_order>1 ? METTS_GSE_STEPS : 0;
                for (int k=0; k<nt; ++k)
                    {
                    samples[k].push_back(normv0*innerC(w,A,v));
                    if (k<nt-1)
                        {
                        if (k<nexpand)
                            {
                            v = metts_expand_real_time(v,dtr,gse_order);
                            w = metts_expand_real_time(w,dtr,gse_order);
                            }
                        v = tdvp_step(H_,v,dtr,2,tdvp_niter);
                        v.normalize();
                        w = tdvp_step(H_,w,dtr,2,tdvp_niter);
                        }
                    }
                }
            cps = collapse_to_cps(phi,basis_ops[it % nbasis],rng,eigcache);
            }

        // Same reachable-only-with-an-oversized-nwarmup guard as
        // metts_vev() above.
        if (samples[0].empty())
            throw std::invalid_argument("Chain::metts_dynamical_correlator: no samples were retained (nwarmup >= nwarmup+nsamples?)");
        std::vector<Cplx> means(nt,Cplx(0.0,0.0));
        std::vector<double> stderrs(nt,0.0);
        for (int k=0; k<nt; ++k)
            {
            Cplx mean = 0;
            for (auto& v : samples[k]) mean += v;
            mean /= double(samples[k].size());
            double var = 0.0;
            for (auto& v : samples[k])
                {
                double d = std::abs(v-mean);
                var += d*d;
                }
            double stderr_ = samples[k].size()>1
                ? std::sqrt(var/double(samples[k].size()-1)/double(samples[k].size())) : 0.0;
            means[k] = mean;
            stderrs[k] = stderr_;
            }
        return {means,stderrs};
        }

    // Global subspace expansion: enriches phi's local bases with a Krylov
    // subspace {phi, H*phi, H^2*phi, ...} of dimension krylov_order, then
    // discards the least significant directions via density-matrix
    // truncation -- the Yang-White scheme (arXiv:2005.06104) that lets
    // one-site TDVP grow bond dimension the way two-site TDVP does via
    // SVD. Since 2026-12-10 it runs gse_add_basis() above, dmrgpy's own
    // copy of TDVP/basisextension.h's addBasis() with the noise floor and
    // the re-orthogonalization, and then checks its answer (below). A
    // flat per-order cutoff (one entry per one of the krylov_order-1 MPO
    // applications) is what TDVP/sample/run.cc uses. When maxdim>0 each
    // Krylov application is capped at that bond dimension instead of
    // truncated by the cutoff (README's "typical strategy" once phi's
    // bond dimension is no longer small); quench_tdvp_gse,
    // evolve_and_measure_tdvp_gse and metts_imaginary_evolve pass 0, and
    // cliksession.py's expand() passes the chain's maxm.
    //
    // The certificate: 1-F between phi and the answer above
    // GSE_FIDELITY_TOL, or an enlarged tensor off an isometry by more than
    // GSE_ISOMETRY_TOL, returns phi unexpanded and counts the call in
    // gse_rejections_, which Python reads with take_gse_rejections() and
    // warns on (pyitensor/gse.py's warn_session_rejections).
    MPS
    global_subspace_expand(MPO const& H, MPS phi, int krylov_order,
                            double cutoff, int maxdim) const
        {
        // krylov_order<=1 means zero Krylov companions (krylov_order-1
        // MPO applications) -- a no-op, mirrored by pyitensor/gse.py's own
        // identical guard. Without this, krylov_order<=0 would make
        // krylov_order-1 negative, which as the std::vector<...> size
        // argument just below underflows to a huge unsigned value and
        // throws std::length_error instead of doing nothing.
        if (krylov_order<=1) return phi;
        if (state_vanishes(phi)) return phi; // no direction to add
        MPS const input = phi;
        // The enlarged bonds are capped at maxm_ inside the sweep, as
        // pyitensor/gse.py's bond_maxdim: each bond keeps the state's own
        // rank and at most maxm_ minus it new directions. Without a cap
        // the bonds grew with no ceiling (n=20, default settings: 370,
        // 9x maxm). The cap used to be two position() sweeps at
        // MaxDim=maxm_ after the expansion, and that is the wrong shape:
        // the directions the expansion adds carry zero weight in phi, so
        // an SVD of the bond tensor keeps its nonzero part and completes
        // it by arbitrary vectors, not by the Krylov ones. At 8 sites and
        // maxm=64 v3 TD of an end orbital of a spinful Hubbard chain then
        // stayed trapped (0.1806 against 0.1734, 2026-12-18b audit,
        // finding 2), and a Cutoff>=0 sweep dropped them altogether
        // (2026-09-24c audit, finding 14). Do NOT truncate the result by
        // a sweep.
        double iso_err = gse_add_basis(phi,H,krylov_order,cutoff,maxdim,
                maxm_,!verbose_,
                sketch_from(maxLinkDim(H),SKETCH_APPLY_BOND),
                sketch_depth_>0 ? &sketch_stream_ : nullptr);
        // the certificate, on the state that is returned: one overlap and
        // two norms (a zero phi has no state to keep)
        double nin = std::abs(innerC(input,input));
        if (nin > 0)
            {
            double nout = std::abs(innerC(phi,phi));
            double fid = nout > 0
                ? std::abs(innerC(input,phi))/std::sqrt(nin*nout) : 0.0;
            if (1.0-fid > GSE_FIDELITY_TOL || iso_err > GSE_ISOMETRY_TOL)
                {
                ++gse_rejections_;
                return input;
                }
            }
        return phi;
        }

    // How many expansions global_subspace_expand() returned unexpanded
    // since the last read; the read resets the count.
    int
    take_gse_rejections()
        {
        int n = gse_rejections_;
        gse_rejections_ = 0;
        return n;
        }

    double
    cvm_dynamical_correlator(std::vector<MOTerm> const& terms_i,
                             std::vector<MOTerm> const& terms_j,
                             double omega, double eta, double energy,
                             double tol, int max_it) const
        {
        if (!have_wf0_) throw std::runtime_error("Chain::cvm_dynamical_correlator called before gs_energy");
        auto S1 = mpo_from_terms(terms_i);
        auto S2 = mpo_from_terms(terms_j);
        auto args = Args("Cutoff",cutoff_,"MaxDim",maxm_);
        const Cplx z(omega+energy,eta);
        auto ampo = AutoMPO(sites_);
        ampo += z,"Id",1;
        auto zId = to_mpo_unit(ampo); // svdMPO skips |z| below 1E-14, see mo_terms.h
        // not ITensor's sum(): omega+energy cancels a constant of H (see sum_mpo)
        auto A = sum_mpo((-1.0)*H_,zId);
        auto b = apply_mpo(S2,wf0_,args);
        auto x = bicstab(A,b,tol,max_it,args);
        Cplx G = innerC(wf0_,S1,x);
        return -G.imag()/M_PI;
        }

    // One sweep of the variational correction vector, as pyitensor's
    // ddmrg.correction_vector records it.
    struct DdmrgSweep
        {
        double W = 0.0;
        int solves = 0, at_cap = 0, negative = 0;
        double max_residual = 0.0;
        double min_curvature = std::numeric_limits<double>::infinity();
        long matvecs = 0;
        double seconds = 0.0;
        // sum over the two-site updates of W(after the split) - W(after
        // the local solve), pyitensor/ddmrg.py's "loss"
        double loss = 0.0;
        // the relative norm^2 of B|GS> the density-matrix apply of a sector
        // lost, 1 - <b|b>/<GS|B^dag B|GS>; 0 without a sector (exact apply)
        double b_lost = 0.0;
        };

    // The terms H H and H of the operator set of the variational
    // correction vector, with the numbers set by the caller.
    opset::OperatorSet
    ddmrg_operator_set(Cplx c2, Cplx c1, Cplx scalar) const
        {
        opset::OperatorSet op;
        op.add(c2,{H_,H_});
        op.add(c1,{H_});
        op.scalar = scalar;
        return op;
        }

    // (<H H> set, <H> set, ||H gs||^2 exact, <H> exact) on the normalized
    // ground state, the port of pyitensor's Chain.ddmrg_operator_check:
    // cvm.py turns them into <GS|M|GS> and its exact value at every
    // frequency and raises when they differ. The exact pair is ITensor's
    // innerC(A,x,B,y) and innerC(x,A,y).
    std::vector<double>
    ddmrg_operator_check() const
        {
        if (!have_wf0_)
            throw std::runtime_error("Chain::ddmrg_operator_check called before gs_energy");
        double n0 = innerC(wf0_,wf0_).real();
        auto v = ddmrg_operator_set(1.0,1.0,0.0).term_matrix_elements(wf0_,wf0_);
        return {v[0].real()/n0, v[1].real()/n0,
                innerC(H_,wf0_,H_,wf0_).real()/n0,
                innerC(wf0_,H_,wf0_).real()/n0};
        }

    // <a|O|b> for an operator set given as (coef, [MPO, ...]) terms, the
    // first MPO of a list acting first, with nothing compressed.
    Cplx
    operator_set_matrix_element(std::vector<std::pair<Cplx,std::vector<MPO>>> const& terms,
                                Cplx scalar, MPS const& a, MPS const& b) const
        {
        opset::OperatorSet op;
        for (auto const& t : terms) op.add(t.first,t.second);
        op.scalar = scalar;
        return op.matrix_element(a,b);
        }

    // Variational (Jeckelmann) correction vector, the port of
    // pyitensor/ddmrg.py: minimize W(x) = <x|M|x> - 2 Re<b|x> over MPS by
    // two-site sweeping, with M = (H-c)^2 + eta^2, c = energy+omega, and
    // b = -eta B|GS>. Returns (-W_min/(pi*eta), x, one record per sweep),
    // A = B^dagger being checked by cvm.py before the call. The local
    // problem M_eff theta = rhs is solved by conjugate gradient on the
    // two-site block, which is exact (no truncation between iterations),
    // with at most local_maxiter iterations to a relative residual of
    // 1e-10, and the split back into two sites is the only truncation, as
    // in ground-state DMRG.
    //
    // M is the operator set H H - 2c H + (c^2+eta^2) (operator_set.h): two
    // layers of the uncompressed H, H itself and a number, never one MPO,
    // so it is exact at any size and cutoff and its local action is
    // bounded below by eta^2. The compressed MPO it replaces lost
    // positivity from about 16 sites on a Kondo chain (-0.152 against
    // +4.0e-4 on 44 sites at eta 0.02). cvm.py checks it on the ground
    // state (ddmrg_operator_check). b is applied exactly without a sector
    // (exact_apply_mpo), so W of any x is not below the exact minimum; in
    // a sector, where exact_apply_mpo is not defined, by the
    // density-matrix apply at Cutoff 1e-16 and no bond limit. The start is
    // b (or x0) made left-canonical with nothing truncated and brought
    // back to site 1 truncated to maxdim, as on "python". Nothing here
    // meets an absolute threshold of ITensor (the CG tolerance is relative
    // to |rhs| and the SVD cutoff to the weight), so no unit scale is
    // needed. nsweeps is the largest number of sweeps: they end once W no
    // longer moves.
    std::tuple<double,MPS,std::vector<DdmrgSweep>>
    ddmrg_correction_vector(std::vector<MOTerm> const& terms_i,
                            std::vector<MOTerm> const& terms_j,
                            double omega, double eta, double energy,
                            int maxdim, int nsweeps,
                            MPS const* x0, int local_maxiter) const
        {
        (void) terms_i; // A = B^dagger, only B enters, as on "python"
        if (!have_wf0_)
            throw std::runtime_error("Chain::ddmrg_correction_vector called before gs_energy");
        auto S2 = mpo_from_terms(terms_j);
        double c = energy+omega;
        auto M = ddmrg_operator_set(1.0,-2.0*c,c*c+eta*eta);
        MPS b;
        double b_lost = 0.0;
        if (has_sector_)
            {
            b = apply_mpo(S2,wf0_,Args("Cutoff",1E-16,"MaxDim",1000000));
            double ex = innerC(S2,wf0_,S2,wf0_).real();
            if (ex>0.0) b_lost = 1.0 - innerC(b,b).real()/ex;
            }
        else
            b = exact_apply_mpo(S2,wf0_);
        b = (-eta)*b;
        MPS x = x0 ? *x0 : b;
        int n = length(x);
        x.position(n,{"Cutoff",-1.0,"MaxDim",1000000});
        x.position(1,{"Cutoff",-1.0,"MaxDim",maxdim});
        auto sargs = Args("Cutoff",cutoff_,"MaxDim",maxdim);
        // operator environments LM/RM, one tensor per term (bra x primed,
        // ket x), and overlap environments <x|b> whose free legs are x's
        // (primed) links and b's links.
        std::vector<std::vector<ITensor>> LM(n+2), RM(n+2);
        std::vector<ITensor> Lo(n+2), Ro(n+2);
        auto envO = [&](std::vector<ITensor>& E, int i, int prev)
            {
            ITensor bra = dag(x.A(i));
            for (auto const& I : inds(bra))
                if (hasTags(I,"Link")) bra = prime(bra,I);
            ITensor T = E[prev] ? E[prev]*b.A(i) : b.A(i);
            T *= bra;
            E[i] = T;
            };
        DdmrgSweep rec;
        auto cg = [&](std::function<ITensor(ITensor const&)> const& mv,
                      ITensor const& rhs, ITensor x1)
            {
            double bn = norm(rhs);
            rec.solves += 1;
            if (bn==0.0) return 0.0*rhs;
            ITensor r = rhs - mv(x1);
            ITensor p = r;
            double rs = norm(r); rs *= rs;
            int it = 0;
            bool conv = false, neg = false;
            for (;it<local_maxiter;++it)
                {
                if (std::sqrt(rs)<=1E-10*bn) { conv = true; break; }
                ITensor Ap = mv(p);
                double den = eltC(dag(p)*Ap).real();
                double pp = norm(p); pp *= pp;
                rec.min_curvature = std::min(rec.min_curvature,den/pp);
                if (den<0.0) neg = true;
                if (den==0.0) break;
                double alpha = rs/den;
                x1 += alpha*p;
                r -= alpha*Ap;
                double rsn = norm(r); rsn *= rsn;
                p = r + (rsn/rs)*p;
                rs = rsn;
                }
            if (!conv && std::sqrt(rs)<=1E-10*bn) conv = true;
            rec.at_cap += conv ? 0 : 1;
            rec.negative += neg ? 1 : 0;
            rec.max_residual = std::max(rec.max_residual,std::sqrt(rs)/bn);
            rec.matvecs += it + 1;
            return x1;
            };
        auto local = [&](int i, bool right)
            {
            ITensor theta = x.A(i)*x.A(i+1);
            std::vector<ITensor> const& L = LM[i-1];
            std::vector<ITensor> const& R = RM[i+2];
            auto mv = [&](ITensor const& v) { return M.product(L,R,v,i); };
            ITensor rhs = b.A(i)*b.A(i+1);
            if (Lo[i-1]) rhs *= Lo[i-1];
            if (Ro[i+2]) rhs *= Ro[i+2];
            rhs.mapPrime(1,0);
            theta = cg(mv,rhs,theta);
            // the local functional <t|M|t> - 2 Re<rhs|t>, one product
            auto wloc = [&](ITensor const& t)
                {
                return eltC(dag(t)*mv(t)).real() - 2.0*eltC(dag(rhs)*t).real();
                };
            double w_sol = wloc(theta);
            if (right)
                {
                auto li = commonInds(theta,x.A(i));
                auto [U,S,V] = svd(theta,li,sargs);
                x.ref(i) = U;
                x.ref(i+1) = S*V;
                }
            else
                {
                auto li = commonInds(theta,x.A(i+1));
                auto [U,S,V] = svd(theta,li,sargs);
                x.ref(i+1) = U;
                x.ref(i) = V*S;
                }
            rec.loss += wloc(x.A(i)*x.A(i+1)) - w_sol;
            rec.matvecs += 2;
            };
        std::vector<DdmrgSweep> sweeps;
        for (int sw=0;sw<nsweeps;++sw)
            {
            auto t0 = std::chrono::steady_clock::now();
            rec = DdmrgSweep();
            for (auto& E : LM) E.clear();
            for (auto& E : RM) E.clear();
            for (int i=n;i>=3;--i) { RM[i] = M.extend(RM[i+1],x,i); envO(Ro,i,i+1); }
            for (int i=1;i<n;++i)
                {
                local(i,true);
                if (i<n-1) { LM[i] = M.extend(LM[i-1],x,i); envO(Lo,i,i-1); }
                }
            for (int i=n-1;i>=1;--i)
                {
                local(i,false);
                if (i>1) { RM[i+1] = M.extend(RM[i+2],x,i+1); envO(Ro,i+1,i+2); }
                }
            rec.W = M.matrix_element(x,x).real() - 2.0*innerC(b,x).real();
            rec.b_lost = b_lost;
            rec.seconds = std::chrono::duration<double>(
                std::chrono::steady_clock::now()-t0).count();
            sweeps.push_back(rec);
            // pyitensor/ddmrg.py's _settled: W moved by at most 1e-6 of
            // itself, or by less than a tenth of what the truncations of an
            // average half sweep lost, with every local solve converged
            if (sweeps.size()>1 && rec.at_cap==0)
                {
                double dW = std::fabs(rec.W-sweeps[sweeps.size()-2].W);
                if (dW<=std::max(1E-6*std::fabs(rec.W),0.05*std::fabs(rec.loss)))
                    break;
                }
            }
        double W = sweeps.empty()
            ? M.matrix_element(x,x).real() - 2.0*innerC(b,x).real()
            : sweeps.back().W;
        return std::make_tuple(-W/(M_PI*eta),x,sweeps);
        }

    MPS
    apply_inverse(std::vector<MOTerm> const& terms, MPS const& wf,
                  double tol, int max_it) const
        {
        auto A = mpo_from_terms(terms);
        auto args = Args("Cutoff",cutoff_,"MaxDim",maxm_);
        return bicstab(A,wf,tol,max_it,args);
        }

    // ---- two-site sweeps for a linear system, the port of
    // pyitensor/implicit.py (_galerkin_sweep, lanczos_fom, linear_solve)
    // and pyitensor/resolvent.py (resolvent_solve). Dense indices only.

    // Counters of one sweep, incremented by galerkin_sweep.
    struct SweepStats
        {
        int solves = 0, at_cap = 0;
        long matvecs = 0;
        double discarded = 0.0;
        };

    // c solving (z - T) c = e1 for the Lanczos tridiagonal T (diagonal
    // `al`, off-diagonal `be`, one shorter), by Gaussian elimination with
    // partial pivoting (the algorithm of LAPACK's zgtsv; scipy's
    // solve_banded on "python" pivots the same way).
    static std::vector<Cplx>
    tridiagonal_resolvent(std::vector<double> const& al,
                          std::vector<double> const& be, Cplx z)
        {
        int n = (int)al.size();
        std::vector<Cplx> d(n), dl(std::max(n-1,0)), du(std::max(n-1,0)), b(n,0.0);
        for (int k=0;k<n;++k) d[k] = z - al[k];
        for (int k=0;k<n-1;++k) { dl[k] = -be[k]; du[k] = -be[k]; }
        b[0] = 1.0;
        std::vector<Cplx> du2(std::max(n-2,0),0.0);
        for (int k=0;k<n-1;++k)
            {
            if (std::abs(d[k])>=std::abs(dl[k]))
                {
                if (d[k]==Cplx(0.0)) throw std::runtime_error("tridiagonal_resolvent: singular");
                Cplx mult = dl[k]/d[k];
                d[k+1] -= mult*du[k];
                b[k+1] -= mult*b[k];
                }
            else
                {
                Cplx mult = d[k]/dl[k];
                d[k] = dl[k];
                Cplx temp = d[k+1];
                d[k+1] = du[k] - mult*temp;
                if (k<n-2)
                    {
                    du2[k] = du[k+1];
                    du[k+1] = -mult*du2[k];
                    }
                du[k] = temp;
                Cplx tb = b[k];
                b[k] = b[k+1];
                b[k+1] = tb - mult*b[k+1];
                }
            }
        if (d[n-1]==Cplx(0.0)) throw std::runtime_error("tridiagonal_resolvent: singular");
        b[n-1] /= d[n-1];
        if (n>1) b[n-2] = (b[n-2] - du[n-2]*b[n-1])/d[n-2];
        for (int k=n-3;k>=0;--k)
            b[k] = (b[k] - du[k]*b[k+1] - du2[k]*b[k+2])/d[k];
        return b;
        }

    // x solving (z - H) x = rhs for a Hermitian H given by its product
    // mvh, the port of implicit.py's lanczos_fom: Lanczos on the residual
    // of x0, the Galerkin solution in the Krylov space from the
    // tridiagonal, the residual |beta_k c_k| checked every `check` steps
    // against tol |rhs|. The Krylov vectors are kept while they fit in
    // fom_basis_bytes() and the update is summed from them; past the cap
    // they are dropped and a second pass of the recurrence sums the
    // update, at twice the products. Both routes give the same tensor to
    // the bit. Returns (x, relative residual, products with H).
    static std::tuple<ITensor,double,long>
    lanczos_fom(std::function<ITensor(ITensor const&)> const& mvh, Cplx z,
                ITensor const& rhs, ITensor const& x0, double tol,
                int maxiter, int check = 10)
        {
        double bn = norm(rhs);
        if (bn==0.0) return std::make_tuple(0.0*rhs,0.0,0L);
        ITensor r0 = rhs - (z*x0 - mvh(x0));
        long nmv = 1;
        double n0 = norm(r0);
        if (n0<=tol*bn) return std::make_tuple(x0,n0/bn,nmv);
        ITensor q = r0/n0, qm;
        long per = (long)dim(inds(q))*(long)sizeof(Cplx);
        long cap = fom_basis_bytes();
        bool keep = per<=cap;
        std::vector<ITensor> basis;
        std::vector<double> al, be;
        double beta = 0.0, est = std::numeric_limits<double>::infinity();
        double amax = 0.0;
        std::vector<Cplx> c;
        for (int k=0;k<maxiter;++k)
            {
            if (keep)
                {
                if ((long)(basis.size()+1)*per<=cap) basis.push_back(q);
                else { keep = false; basis.clear(); basis.shrink_to_fit(); }
                }
            ITensor w = mvh(q);
            nmv += 1;
            if (qm) w -= beta*qm;
            double a = eltC(dag(q)*w).real();
            w -= a*q;
            al.push_back(a);
            amax = std::max(amax,std::abs(a));
            beta = norm(w);
            be.push_back(beta);
            double scale = std::max(std::abs(z),amax);
            bool breakdown = beta<=1E-14*scale;
            if ((k+1)%check==0 || breakdown || k==maxiter-1)
                {
                c = tridiagonal_resolvent(al,be,z);
                est = std::abs(beta*c.back())*n0;
                if (est<=tol*bn || breakdown) break;
                }
            qm = q;
            q = w/beta;
            }
        int kk = (int)al.size();
        if (keep)
            {
            ITensor upd = (c[0]*n0)*basis[0];
            for (int k=1;k<kk;++k) upd += (c[k]*n0)*basis[k];
            return std::make_tuple(x0+upd,est/bn,nmv);
            }
        q = r0/n0;
        qm = ITensor();
        ITensor upd = (c[0]*n0)*q;
        for (int k=0;k<kk-1;++k)
            {
            ITensor w = mvh(q);
            nmv += 1;
            if (qm) w -= be[k-1]*qm;
            w -= al[k]*q;
            qm = q;
            q = w/be[k];
            upd += (c[k+1]*n0)*q;
            }
        return std::make_tuple(x0+upd,est/bn,nmv);
        }

    // Restarted GMRES for A x = rhs on two-site tensors, the port of
    // pyitensor/implicit.py's gmres: Arnoldi with modified Gram-Schmidt,
    // the small least-squares problem by complex Givens rotations, a
    // restart every `krylov` products, stop at ||rhs - A x|| <= tol ||rhs||
    // or after maxiter products. A cycle that drops the residual by less
    // than a factor of ten doubles the next one (GMRES_GAIN there). ITensor's own gmres() stalled on complex
    // non-Hermitian local problems: on a 6-site non-Hermitian chain, 124
    // and 130 of the 200 local solves at each of two frequencies ended at its cap
    // and the correlator was wrong, where this one converges every solve.
    // Returns (x, relative residual, products with A).
    static std::tuple<ITensor,double,long>
    gmres_local(std::function<ITensor(ITensor const&)> const& A,
                ITensor const& rhs, ITensor x, double tol, int krylov,
                int maxiter)
        {
        double bn = norm(rhs);
        if (bn==0.0) return std::make_tuple(0.0*rhs,0.0,0L);
        ITensor r = rhs - A(x);
        long nmv = 1;
        double beta = norm(r);
        long longest = fom_basis_bytes()/((long)sizeof(Cplx)*(long)dim(inds(r)));
        while (beta>tol*bn && nmv<maxiter)
            {
            int m = std::min<long>(krylov,maxiter-nmv);
            std::vector<ITensor> V{r/beta};
            std::vector<std::vector<Cplx>> Hh(m+1,std::vector<Cplx>(m,0.0));
            std::vector<Cplx> cs(m,1.0), sn(m,0.0), g(m+1,0.0);
            g[0] = beta;
            int used = 0;
            for (int k=0;k<m;++k)
                {
                ITensor w = A(V[k]);
                nmv += 1;
                for (int j=0;j<=k;++j)
                    {
                    Cplx h = eltC(dag(V[j])*w);
                    Hh[j][k] = h;
                    w -= h*V[j];
                    }
                double hn = norm(w);
                Hh[k+1][k] = hn;
                for (int j=0;j<k;++j)
                    {
                    Cplx t = std::conj(cs[j])*Hh[j][k] + std::conj(sn[j])*Hh[j+1][k];
                    Hh[j+1][k] = -sn[j]*Hh[j][k] + cs[j]*Hh[j+1][k];
                    Hh[j][k] = t;
                    }
                double rr = std::sqrt(std::norm(Hh[k][k]) + hn*hn);
                if (rr==0.0) { cs[k] = 1.0; sn[k] = 0.0; }
                else { cs[k] = Hh[k][k]/rr; sn[k] = hn/rr; }
                Hh[k][k] = rr;
                Hh[k+1][k] = 0.0;
                g[k+1] = -sn[k]*g[k];
                g[k] = std::conj(cs[k])*g[k];
                used = k+1;
                if (hn==0.0 || std::abs(g[k+1])<=tol*bn) break;
                V.push_back(w/hn);
                }
            std::vector<Cplx> y(used,0.0);
            for (int i=used-1;i>=0;--i)
                {
                Cplx t = g[i];
                for (int j=i+1;j<used;++j) t -= Hh[i][j]*y[j];
                y[i] = Hh[i][i]==Cplx(0.0) ? Cplx(0.0) : t/Hh[i][i];
                }
            for (int j=0;j<used;++j) x += y[j]*V[j];
            r = rhs - A(x);
            nmv += 1;
            double before = beta;
            beta = norm(r);
            if (beta>0.1*before)
                krylov = std::max<long>(krylov,std::min<long>(2L*krylov,longest));
            }
        return std::make_tuple(x,beta/bn,nmv);
        }

    // gmres_local from a start x whose residual r is known, relative to
    // bn. It stops on the residual of the least-squares problem and does
    // not form the true one again, so it is for tolerances far above
    // rounding (implicit_evolve_with).
    static ITensor
    gmres_from(std::function<ITensor(ITensor const&)> const& A, ITensor x,
               ITensor r, double bn, double tol, int krylov, int maxiter)
        {
        double beta = norm(r);
        int nmv = 0;
        while (beta>tol*bn && nmv<maxiter)
            {
            int m = std::min(krylov,maxiter-nmv);
            std::vector<ITensor> V{r/beta};
            std::vector<std::vector<Cplx>> Hh(m+1,std::vector<Cplx>(m,0.0));
            std::vector<Cplx> cs(m,1.0), sn(m,0.0), g(m+1,0.0);
            g[0] = beta;
            int used = 0;
            bool done = false;
            for (int k=0;k<m;++k)
                {
                ITensor w = A(V[k]);
                nmv += 1;
                for (int j=0;j<=k;++j)
                    {
                    Cplx h = eltC(dag(V[j])*w);
                    Hh[j][k] = h;
                    w -= h*V[j];
                    }
                double hn = norm(w);
                for (int j=0;j<k;++j)
                    {
                    Cplx t = std::conj(cs[j])*Hh[j][k] + std::conj(sn[j])*Hh[j+1][k];
                    Hh[j+1][k] = -sn[j]*Hh[j][k] + cs[j]*Hh[j+1][k];
                    Hh[j][k] = t;
                    }
                double rr = std::sqrt(std::norm(Hh[k][k]) + hn*hn);
                if (rr==0.0) { cs[k] = 1.0; sn[k] = 0.0; }
                else { cs[k] = Hh[k][k]/rr; sn[k] = hn/rr; }
                Hh[k][k] = rr;
                g[k+1] = -sn[k]*g[k];
                g[k] = std::conj(cs[k])*g[k];
                used = k+1;
                done = (hn==0.0 || std::abs(g[k+1])<=tol*bn);
                if (done) break;
                V.push_back(w/hn);
                }
            std::vector<Cplx> y(used,0.0);
            for (int i=used-1;i>=0;--i)
                {
                Cplx t = g[i];
                for (int j=i+1;j<used;++j) t -= Hh[i][j]*y[j];
                y[i] = Hh[i][i]==Cplx(0.0) ? Cplx(0.0) : t/Hh[i][i];
                }
            ITensor upd = y[0]*V[0];
            for (int j=1;j<used;++j) upd += y[j]*V[j];
            x += upd;
            if (done || nmv>=maxiter) break;
            r -= A(upd);
            nmv += 1;
            beta = norm(r);
            }
        return x;
        }

    // One two-site sweep (a right and a left half sweep) of x, in place,
    // towards (a0 + c0 H) x = b0 psi projected on the tangent space of x
    // at each bond, the port of implicit.py's _galerkin_sweep with d0 = 0:
    // the local operator theta -> a0 theta + c0 H_eff theta from the
    // environments of H alone and the right-hand side b0 P[psi] from the
    // overlap environments <x|psi>. hermitian (with c0 != 0) takes
    // lanczos_fom on H_eff, otherwise ITensor's restarted GMRES. The split
    // back into two sites is the only truncation, at maxdim and the
    // chain's cutoff_, and its discarded weight, the fraction of
    // |theta|^2 dropped, is summed into st. x has its centre on site 1 on
    // entry and on exit.
    void
    galerkin_sweep(MPS& x, MPS const& psi, MPO const& H, Cplx a0, Cplx c0,
                   Cplx b0, int maxdim, double tol, int krylov, int maxiter,
                   bool hermitian, SweepStats& st) const
        {
        int n = length(x);
        auto sargs = Args("Cutoff",cutoff_,"MaxDim",maxdim);
        std::vector<ITensor> LM(n+2), RM(n+2), Lo(n+2), Ro(n+2);
        auto envM = [&](std::vector<ITensor>& E, int i, int prev)
            {
            ITensor T = E[prev] ? E[prev]*x.A(i) : x.A(i);
            T *= H.A(i);
            T *= dag(prime(x.A(i)));
            E[i] = T;
            };
        auto envO = [&](std::vector<ITensor>& E, int i, int prev)
            {
            ITensor bra = dag(x.A(i));
            for (auto const& I : inds(bra))
                if (hasTags(I,"Link")) bra = prime(bra,I);
            ITensor T = E[prev] ? E[prev]*psi.A(i) : psi.A(i);
            T *= bra;
            E[i] = T;
            };
        auto local = [&](int i, bool right)
            {
            ITensor theta = x.A(i)*x.A(i+1);
            auto mvh = [&,i](ITensor const& v)
                {
                ITensor w = v;
                if (LM[i-1]) w *= LM[i-1];
                w *= H.A(i);
                w *= H.A(i+1);
                if (RM[i+2]) w *= RM[i+2];
                w.noPrime();
                return w;
                };
            ITensor rhs = psi.A(i)*psi.A(i+1);
            if (Lo[i-1]) rhs *= Lo[i-1];
            if (Ro[i+2]) rhs *= Ro[i+2];
            rhs.mapPrime(1,0);
            rhs *= b0;
            double res = 0.0;
            long nmv = 0;
            if (norm(rhs)==0.0) theta = 0.0*theta;
            else if (hermitian && c0!=Cplx(0.0))
                {
                // a0 + c0 H = -c0 (z - H) with z = -a0/c0
                auto out = lanczos_fom(mvh,-a0/c0,rhs/(-c0),theta,tol,maxiter);
                theta = std::get<0>(out);
                res = std::get<1>(out);
                nmv = std::get<2>(out);
                }
            else
                {
                auto mv = [&](ITensor const& v) { return a0*v + c0*mvh(v); };
                auto out = gmres_local(mv,rhs,theta,tol,krylov,maxiter);
                theta = std::get<0>(out);
                res = std::get<1>(out);
                nmv = std::get<2>(out);
                }
            st.solves += 1;
            st.matvecs += nmv;
            st.at_cap += res>tol ? 1 : 0;
            double nt = norm(theta);
            ITensor U, S, V;
            if (right)
                {
                auto li = commonInds(theta,x.A(i));
                std::tie(U,S,V) = svd(theta,li,sargs);
                x.ref(i) = U;
                x.ref(i+1) = S*V;
                }
            else
                {
                auto li = commonInds(theta,x.A(i+1));
                std::tie(U,S,V) = svd(theta,li,sargs);
                x.ref(i+1) = U;
                x.ref(i) = V*S;
                }
            if (nt>0.0)
                {
                double ns = norm(S);
                st.discarded += std::max(0.0,1.0-(ns*ns)/(nt*nt));
                }
            };
        for (int i=n;i>=3;--i) { envM(RM,i,i+1); envO(Ro,i,i+1); }
        for (int i=1;i<n;++i)
            {
            local(i,true);
            if (i<n-1) { envM(LM,i,i-1); envO(Lo,i,i-1); }
            }
        for (int i=n-1;i>=1;--i)
            {
            local(i,false);
            if (i>1) { envM(RM,i+1,i+2); envO(Ro,i+1,i+2); }
            }
        x.leftLim(0);
        x.rightLim(2);
        }

    // ||sum_i (a_i A + b_i)|x_i>||, the residual of a Ritz vector
    // sum_i c_i|x_i> of A when a_i = c_i and b_i = -lambda c_i
    // (cliksession.py). By the sketch, compressed to a weight of 1e-3
    // shared by the bonds, as residual_with, at bond dimension at most
    // maxdim, which the caller sets above that of the x_i, since the
    // residual is the part of A r outside their span: the norm is then a
    // lower bound, low by the weight the cap drops. The MPO of A^dag A is
    // never formed. Returns -1 where the session does not take the
    // sketch, and the caller then forms the matrix elements of A^dag A.
    double
    combination_norm(MPO const& A, std::vector<MPS> const& xs,
                     std::vector<Cplx> const& a,
                     std::vector<Cplx> const& b, int maxdim) const
        {
        if (xs.empty() || xs.size()!=a.size() || xs.size()!=b.size())
            throw std::invalid_argument("Chain::combination_norm: need as many coefficients of each kind as states, at least one");
        for (auto const& x : xs) require_sites(A,x,"combination_norm");
        if (maxdim<1)
            throw std::invalid_argument("Chain::combination_norm: maxdim must be at least 1");
        if (!takes_sketch()) return -1.0;
        std::vector<sketch::Term> terms;
        for (size_t i=0; i<xs.size(); ++i)
            {
            terms.push_back({a[i],&A,&xs[i]});
            terms.push_back({b[i],nullptr,&xs[i]});
            }
        std::mt19937_64 rng(0);
        auto r = sketch::compress_sum(terms,maxdim,1E-3/(length(xs[0])-1),rng,true);
        return norm(r(length(r)));
        }

    // combination_norm for several Ritz vectors of one Krylov basis: the
    // norm of sum_i (a[k][i] A + b[k][i])|x_i> for each k, equal to
    // combination_norm(A,xs,a[k],b[k],maxdim) one by one, but with the
    // states and A converted to arrays once and the first sweep of the
    // sketch, which draws the random states and reads no coefficient, run
    // once per size of the sketch for all k (sketch::compress_sum_norms).
    // Every entry is -1 where the session does not take the sketch.
    std::vector<double>
    combination_norms(MPO const& A, std::vector<MPS> const& xs,
                      std::vector<std::vector<Cplx>> const& a,
                      std::vector<std::vector<Cplx>> const& b, int maxdim) const
        {
        if (xs.empty() || a.size()!=b.size())
            throw std::invalid_argument("Chain::combination_norms: need at least one state and as many lists of each kind of coefficient");
        for (size_t k=0;k<a.size();++k)
            if (a[k].size()!=xs.size() || b[k].size()!=xs.size())
                throw std::invalid_argument("Chain::combination_norms: need one coefficient of each kind per state in every list");
        for (auto const& x : xs) require_sites(A,x,"combination_norms");
        if (maxdim<1)
            throw std::invalid_argument("Chain::combination_norms: maxdim must be at least 1");
        if (!takes_sketch() || a.empty()) return std::vector<double>(a.size(),-1.0);
        std::vector<sketch::Term> terms;
        std::vector<std::vector<Cplx>> coefs(a.size());
        for (size_t i=0;i<xs.size();++i)
            {
            terms.push_back({a[0][i],&A,&xs[i]});
            terms.push_back({b[0][i],nullptr,&xs[i]});
            for (size_t k=0;k<a.size();++k)
                {
                coefs[k].push_back(a[k][i]);
                coefs[k].push_back(b[k][i]);
                }
            }
        return sketch::compress_sum_norms(terms,coefs,maxdim,1E-3/(length(xs[0])-1),0,true);
        }

    // residual_norm on a built MPO.
    double
    residual_with(MPO const& A, MPS const& x, MPS const& b) const
        {
        if (takes_state_sketch())
            {
            std::mt19937_64 rng(0);
            auto r = compress_states({{1.0,&A,&x},{-1.0,nullptr,&b}},
                                     1000000,1E-3/(length(x)-1),rng);
            // terms of two sectors, or a sum that vanishes, come from the
            // density matrices, with the centre elsewhere
            if (hasQNs(r(1)))
                return state_vanishes(r) ? 0.0 : std::sqrt(std::abs(innerC(r,r)));
            return norm(r(length(r)));
            }
        auto Ax = exact_apply_mpo(A,x);
        MPS mb = b;
        mb *= Cplx(-1.0,0.0);
        auto r = exact_sum_right_canonical({Ax,mb});
        return norm(r(1));
        }

    // A^-1 wf by two-site sweeps with local GMRES, the port of
    // pyitensor/implicit.py's linear_solve (and of the "python" session's
    // apply_inverse_sweep), truncated to the chain's cutoff_/maxm_. The
    // start is wf; it is returned only when it already meets tol.
    // Otherwise the sweeps stop once ||A x - wf|| <= tol, after nsweeps,
    // or once a sweep does not lower the smallest residual of the sweeps
    // before it by a tenth, and the swept iterate of smallest residual is
    // returned. Returns (x, residual history), the history starting with
    // the residual of the start. A start that does not meet tol takes one
    // expansion before the sweeps when a term of A skips a site and a
    // bond of wf is below full (start_takes_expansion): from Cdag_0|GS>
    // of a Hubbard chain the sweeps never opened its first bond, and
    // <b|x> of z - H was 0.76 off on 4 sites (2026-12-18b audit). Once a
    // sweep does not improve and the bonds of x are below maxm_, each
    // further sweep is preceded by an expansion (linear_solve's widen).
    std::pair<MPS,std::vector<double>>
    apply_inverse_sweep(std::vector<MOTerm> const& terms, MPS const& wf,
                        double tol, int nsweeps) const
        {
        reject_sector("apply_inverse_sweep");
        if (length(wf)<2) throw std::invalid_argument("Chain::apply_inverse_sweep needs at least 2 sites");
        auto A = mpo_from_terms(terms);
        MPS x = wf;
        x.position(1,{"Cutoff",-1.0,"MaxDim",std::max(1000000,maxLinkDim(x))});
        std::vector<double> history{residual_with(A,x,wf)};
        if (history[0]<=tol) return {x,history};
        if (start_takes_expansion(terms,x,maxm_)) x = expand_start(A,x);
        MPS best = x;
        bool have = false;
        double best_res = std::numeric_limits<double>::infinity();
        bool wide = false;
        MPO K = A;
        for (int k=0;k<nsweeps;++k)
            {
            SweepStats st;
            if (wide) x = expand_start(K,x);
            galerkin_sweep(x,wf,A,0.0,1.0,1.0,maxm_,1E-10,30,300,false,st);
            double res = residual_with(A,x,wf);
            history.push_back(res);
            bool improved = res<0.9*best_res;
            if (res<best_res) { best = x; best_res = res; have = true; }
            if (res<=tol) break;
            if (!improved)
                {
                if (wide || maxLinkDim(x)>=maxm_) break;
                wide = true;
                auto ampo = ampo_from_terms(terms);
                ampo += -innerC(wf,A,wf)/innerC(wf,wf).real(),"Id",1;
                K = to_mpo_unit(ampo);
                }
            }
        if (!have) best = x;
        return {best,history};
        }

    // One record of resolvent_solve.
    struct ResolventRecord
        {
        Cplx G = 0.0;
        std::vector<Cplx> G_sweeps;
        double change = std::numeric_limits<double>::quiet_NaN(); // none after one sweep
        std::vector<double> discarded, seconds;
        std::vector<int> solves, at_cap;
        std::vector<long> matvecs;
        int sweeps = 0;
        double bnorm = 0.0, anorm = 0.0;
        // the cost of a warm solve that resolvent_correlator dropped and
        // redid from b before this one, 0 when there was none
        long redo_solves = 0, redo_at_cap = 0, redo_matvecs = 0;
        double redo_seconds = 0.0;
        };

    // Whether a record of resolvent_solve passes its own certificate, the
    // port of pyitensor/resolvent.py's certified: 100 times the discarded
    // weight of the last sweep at most tol, and the last change at most a
    // tenth of tol. A record with no sweep is not certified.
    static bool
    resolvent_certified(ResolventRecord const& r, double tol)
        {
        if (r.discarded.empty() || std::isnan(r.change)) return false;
        return 100.0*r.discarded.back()<=tol && r.change<=0.1*tol;
        }

    // y solving (z - H) y = b by two-site sweeps, the port of
    // pyitensor/resolvent.py's resolvent_solve: the start is b made
    // canonical and truncated to maxdim, every sweep is galerkin_sweep
    // with a0 = z, c0 = -1, and after each sweep G = <a|y>; the sweeps stop
    // after at least two once the relative change of Im G (monitor_imag)
    // or of G is at most a tenth of tol, relative to |q| with a floor of
    // 1e-10 |a||b|/|Im z|, or after nsweeps. y0, when given, replaces b as
    // the start (the solution at a neighbouring z), and y_out, when
    // given, receives the solution. skips says that a term of H skips a
    // site; then a cold start whose bonds are below full at maxdim takes
    // one expansion after its canonicalization (expand_start), which
    // would remove one made before it (2026-12-18b audit, the start rule
    // of quench_tdvp()). Kwiden, when given, expands the bonds of y before
    // every sweep from the fourth on while they are below maxdim: the
    // sweeps of a y of small rank (one particle) wander for z inside the
    // spectrum (pyitensor/resolvent.py's widen).
    ResolventRecord
    resolvent_solve(MPO const& H, MPS const& b, MPS const& a, bool same,
                    Cplx z, int maxdim, int nsweeps, double tol,
                    bool hermitian, bool monitor_imag,
                    MPS const* y0 = nullptr, MPS* y_out = nullptr,
                    MPO const* Kexpand = nullptr,
                    MPO const* Kwiden = nullptr) const
        {
        ResolventRecord rec;
        rec.bnorm = std::sqrt(std::abs(innerC(b,b)));
        rec.anorm = same ? rec.bnorm : std::sqrt(std::abs(innerC(a,a)));
        if (rec.bnorm==0.0 || rec.anorm==0.0) return rec;
        double floor = 1E-10*rec.anorm*rec.bnorm/std::max(std::abs(z.imag()),1E-300);
        int maxiter = hermitian ? 2000 : 1000;
        double local_tol = hermitian ?
            std::min(resolvent_local_tol(),std::max(1E-10,1E-6*tol)) : 1E-10;
        MPS y = y0 ? *y0 : b;
        int n = length(y);
        y.position(n,{"Cutoff",-1.0,"MaxDim",std::max(1000000,maxLinkDim(y))});
        y.position(1,{"Cutoff",cutoff_,"MaxDim",maxdim});
        if (Kexpand && !y0 && bonds_below_full(y,maxdim)) y = expand_start(*Kexpand,y);
        bool have_prev = false;
        Cplx prev = 0.0;
        for (int k=0;k<nsweeps;++k)
            {
            auto t0 = std::chrono::steady_clock::now();
            SweepStats st;
            if (Kwiden && k>=3 && maxLinkDim(y)<maxdim) y = expand_start(*Kwiden,y);
            galerkin_sweep(y,b,H,z,-1.0,1.0,maxdim,local_tol,30,
                           maxiter,hermitian,st);
            Cplx G = innerC(a,y);
            rec.G = G;
            rec.G_sweeps.push_back(G);
            rec.discarded.push_back(st.discarded);
            rec.solves.push_back(st.solves);
            rec.at_cap.push_back(st.at_cap);
            rec.matvecs.push_back(st.matvecs);
            rec.seconds.push_back(std::chrono::duration<double>(
                std::chrono::steady_clock::now()-t0).count());
            rec.sweeps = k+1;
            Cplx q = monitor_imag ? Cplx(G.imag(),0.0) : G;
            if (have_prev)
                {
                rec.change = std::abs(q-prev)/std::max(std::abs(q),floor);
                if (k+1>=2 && rec.change<=0.1*tol) break;
                }
            prev = q;
            have_prev = true;
            }
        if (y_out) *y_out = y;
        return rec;
        }

    // The resolvent elements <a|(z - H)^-1|b> at every z of zs, b = B wf
    // and a = A^dagger wf applied exactly (exact_apply_mpo), terms_a empty
    // meaning A^dagger = B and a = b; H from terms_h. The session surface
    // of pyitensor/chain.py's resolvent_correlator, which cvmexplicit.py
    // calls for submode="CVM_explicit". The solve at z starts from the
    // solution at the z before it when Im z has the same sign,
    // |z - z_prev| <= |Im z| (pyitensor/resolvent.py's warm_neighbour)
    // and that solution passed its certificate (resolvent_certified), and
    // from b otherwise; a warm solve that ends uncertified is done again
    // from b, and its cost goes into the redo_* fields of the record. A
    // cold start takes the expansion of resolvent_solve when a term of H
    // skips a site: the sweeps from Cdag_0|GS> of a Hubbard chain never
    // opened its first bond, and the spectral function of the end orbital
    // was 0.54 of its peak off on 4 sites and 0.78 on 6. Dense indices
    // only.
    std::vector<ResolventRecord>
    resolvent_correlator(std::vector<MOTerm> const& terms_h,
                         std::vector<MOTerm> const& terms_b,
                         std::vector<MOTerm> const* terms_a, MPS const& wf,
                         std::vector<Cplx> const& zs, int maxdim,
                         int nsweeps, double tol, bool hermitian,
                         bool monitor_imag) const
        {
        reject_sector("resolvent_correlator");
        if (length(wf)<2) throw std::invalid_argument("Chain::resolvent_correlator needs at least 2 sites");
        if (maxdim<1) throw std::invalid_argument("Chain::resolvent_correlator: maxdim must be >= 1");
        auto H = mpo_from_terms(terms_h);
        MPS b = exact_apply_mpo(mpo_from_terms(terms_b),wf);
        MPS a = terms_a ? exact_apply_mpo(mpo_from_terms(*terms_a),wf) : b;
        // the cold starts and the sweeps that do not converge are expanded
        // with H - <H> on b: a constant in H
        // hides the new directions below the cutoff
        bool skips = terms_skip_a_site(terms_h);
        MPO K = H;
        double nb = innerC(b,b).real();
        if (nb>0.0)
            {
            auto ampo = ampo_from_terms(terms_h);
            ampo += -innerC(b,H,b)/nb,"Id",1;
            K = to_mpo_unit(ampo);
            }
        MPO const* Kexpand = skips ? &K : nullptr;
        std::vector<ResolventRecord> out;
        MPS y;
        bool have_y = false;
        for (size_t k=0;k<zs.size();++k)
            {
            Cplx z = zs[k];
            bool warm = have_y && resolvent_warm_start() &&
                ((z.imag()>0)==(zs[k-1].imag()>0)) &&
                std::abs(z-zs[k-1])<=std::abs(z.imag()) &&
                resolvent_certified(out.back(),tol);
            MPS ynew;
            auto rec = resolvent_solve(H,b,a,terms_a==nullptr,z,maxdim,
                                       nsweeps,tol,hermitian,monitor_imag,
                                       warm ? &y : nullptr,&ynew,Kexpand,&K);
            if (warm && !resolvent_certified(rec,tol))
                {
                auto dropped = rec;
                ynew = MPS();
                rec = resolvent_solve(H,b,a,terms_a==nullptr,z,maxdim,
                                      nsweeps,tol,hermitian,monitor_imag,
                                      nullptr,&ynew,Kexpand,&K);
                // the warm solve was paid for: its cost stays in the record
                for (auto v : dropped.solves) rec.redo_solves += v;
                for (auto v : dropped.at_cap) rec.redo_at_cap += v;
                for (auto v : dropped.matvecs) rec.redo_matvecs += v;
                for (auto v : dropped.seconds) rec.redo_seconds += v;
                }
            out.push_back(rec);
            have_y = length(ynew)>0;
            if (have_y) y = ynew;
            }
        return out;
        }

    std::vector<std::complex<double>>
    correlation_matrix(MPS const& wf) const
        {
        int N = sites_.length();
        std::vector<std::complex<double>> out(N*N);
        for (int i=0;i<N;i++)
            {
            for (int j=i;j<N;j++)
                {
                auto ampo = AutoMPO(sites_);
                ampo += 1.0,"Cdag",i+1,"C",j+1;
                auto op = toMPO(ampo);
                auto c = innerC(wf,op,wf);
                out[i*N+j] = c;
                out[j*N+i] = std::conj(c);
                }
            }
        return out;
        }

    // <Cdag_i C_j> for every pair by one environment walk per i, the
    // algorithm of ITensorMPS.jl's correlation_matrix and the port of
    // pyitensor/chain.py's correlation_matrix_sweep. correlation_matrix
    // above builds one AutoMPO per pair and contracts it over the whole
    // chain; here it is about N^2/2 one-site folds.
    //
    // For each a, the orthogonality centre goes to a, so the left part of
    // the chain is the identity. The environment carries Cdag_a, then an
    // F on every site it crosses, and each b > a closes it with C_b and
    // the identity of the right-orthogonal tail. That closing block does
    // not depend on a: the centre starts on site 1 and has reached only
    // site a, so every site b > a still has its first right-orthogonal
    // tensor, and the blocks are built once. A pair then costs one fold and
    // one product of two matrices. This is the
    // Jordan-Wigner form c^dag_a c_b = a^dag_a F_{a+1}...F_{b-1} a_b, with
    // no F on the two end sites, since a^dag_a F_a = a^dag_a. The
    // diagonal is Cdag_a C_a, and the lower triangle is filled by
    // conjugation.
    //
    // Same row-major N*N layout as correlation_matrix, and the same
    // convention: not renormalized, <wf|O|wf> as innerC(wf,op,wf) gives.
    // Like correlation_matrix it covers spinless Fermion sites only (the
    // "C", "Cdag" and "F" names of FermionSite, site-type code 0); other
    // site types are not covered, and are refused here before op() would
    // abort on a missing name.
    //
    // QN sites (set_conserved_sector) need the arrows right: the left
    // base takes its link from psi.A(a-1), the tensor outside the fold,
    // and close_env takes its link from psi.A(s+1) for the same reason, so
    // the delta never meets an index with its own direction. A closing
    // block contracts its right link between the ket and the bra directly.
    std::vector<std::complex<double>>
    correlation_matrix_sweep(MPS const& wf) const
        {
        for (size_t k=0;k<site_types_.size();++k)
            if (site_types_[k]!=0)
                throw std::invalid_argument("Chain::correlation_matrix_sweep: "
                    "only spinless fermion sites (type 0) are covered");
        int N = sites_.length();
        std::vector<std::complex<double>> out(size_t(N)*N,0.0);
        auto psi = wf; // copied, since position() changes the gauge in place

        // Apply a one-site operator to a ket tensor and bring the site
        // index back to prime level 0, as in four_correlation_tensor_sweep.
        auto apply_local = [&](ITensor T, int s, std::string const& name) -> ITensor
            {
            T = T*op(sites_,name,s);
            T.noPrime(TagSet("Site"));
            return T;
            };
        // Fold site s into a left environment E: the ket tensor T (with its
        // operators already applied) against the bra, whose Link indices
        // are primed.
        auto fold = [&](ITensor const& E, ITensor T, int s) -> ITensor
            {
            if (E) T = E*T;
            return T*dag(prime(psi.A(s),TagSet("Link")));
            };
        // Close an environment that ends on site s: the identity of the
        // right-orthogonal tail, then the scalar.
        auto close_env = [&](ITensor E, int s) -> Cplx
            {
            if (s<N)
                {
                auto rn = commonIndex(psi.A(s+1),psi.A(s));
                E = E*delta(dag(prime(rn)),rn);
                }
            return eltC(E);
            };

        psi.position(1);
        std::vector<ITensor> closed(N+1), ketF(N+1);
        for (int b=2; b<=N; ++b)
            {
            // C_b on the right-orthogonal tail: only the left link of the
            // bra is primed, as in the environment it closes
            auto ln = commonIndex(psi.A(b-1),psi.A(b));
            closed[b] = apply_local(psi.A(b),b,"C")*dag(prime(psi.A(b),ln));
            if (b<N) ketF[b] = apply_local(psi.A(b),b,"F");
            }

        for (int a=1; a<=N; ++a)
            {
            psi.position(a);
            ITensor lbase; // default-constructed = trivial "1" when a==1
            if (a>1)
                {
                auto ln = commonIndex(psi.A(a-1),psi.A(a));
                lbase = delta(dag(prime(ln)),ln);
                }
            // diagonal: C first, then Cdag, applied to the ket in turn
            ITensor Tn = apply_local(psi.A(a),a,"C");
            Tn = apply_local(Tn,a,"Cdag");
            out[size_t(a-1)*N+(a-1)] = close_env(fold(lbase,Tn,a),a);
            ITensor run = fold(lbase,apply_local(psi.A(a),a,"Cdag"),a);
            for (int b=a+1; b<=N; ++b)
                {
                if (b>a+1) run = fold(run,ketF[b-1],b-1);
                Cplx val = eltC(run*closed[b]);
                out[size_t(a-1)*N+(b-1)] = val;
                out[size_t(b-1)*N+(a-1)] = std::conj(val);
                }
            }
        return out;
        }

    std::vector<std::complex<double>>
    four_correlation_tensor(MPS const& wf, bool accelerate=true) const
        {
        // One raw AutoMPO per tuple, which ITensor aborts the process on
        // under quantum numbers ("Index does not contain given QN block");
        // four_correlation_tensor_sweep is the same tensor and handles them.
        if (has_sector_)
            throw std::invalid_argument(tinyformat::format(
                "Chain::four_correlation_tensor (ctmode=\"full\") does not "
                "support conserved-sector mode (%s); use ctmode=\"sweep\" "
                "(the default here) or \"explicit\"",sector_string()));
        int N = sites_.length();
        std::vector<std::complex<double>> out(N*N*N*N,0.0);
        auto idx = [N](int i,int j,int k,int l) { return ((i*N+j)*N+k)*N+l; };
        if (accelerate)
            {
            for (int i=0;i<N;i++)
            for (int j=0;j<N;j++)
            for (int k=0;k<N;k++)
            for (int l=0;l<N;l++)
                {
                std::tuple<int,int,int,int> current{i,j,k,l};
                std::tuple<int,int,int,int> conjugate{l,k,j,i};
                if (current<=conjugate)
                    {
                    auto ampo = AutoMPO(sites_);
                    ampo += 1.0,"Cdag",i+1,"C",j+1,"Cdag",k+1,"C",l+1;
                    auto op = toMPO(ampo);
                    auto c = innerC(wf,op,wf);
                    out[idx(i,j,k,l)] = c;
                    if (current!=conjugate) out[idx(l,k,j,i)] = std::conj(c);
                    }
                }
            }
        else
            {
            for (int i=0;i<N;i++)
            for (int j=0;j<N;j++)
            for (int k=0;k<N;k++)
            for (int l=0;l<N;l++)
                {
                auto ampo = AutoMPO(sites_);
                ampo += 1.0,"Cdag",i+1,"C",j+1,"Cdag",k+1,"C",l+1;
                auto op = toMPO(ampo);
                auto c = innerC(wf,op,wf);
                out[idx(i,j,k,l)] = c;
                out[idx(l,k,j,i)] = std::conj(c);
                }
            }
        return out;
        }

    // Native-spinful-site (Electron/Hubbard, site-type code 1) version of
    // four_correlation_tensor() above: returns the same
    // <Cdag_i C_j Cdag_k C_l> tensor, but indexed over the 2*N flat
    // fermionic modes (mode 2*s=up, 2*s+1=down at physical site s) that
    // this chain's N native sites represent -- matching exactly the flat
    // indexing fermionchain.Spinful_Fermionic_Chain_Native's own
    // self.C/self.Cdag use (see jordanwigner_spinful.py's module
    // docstring for the convention). Unlike every other Jordan-Wigner
    // string in this codebase (threaded explicitly at the Python level,
    // see mo_terms.h/build_ampo()), this one instead hands ITensor's own
    // AutoMPO the literal flavor-resolved "Cdagup"/"Cup"/"Cdagdn"/"Cdn"
    // names directly and lets its built-in isFermionic()/fermionicTerm()
    // machinery (autompo.cc) do the threading -- those names all start
    // with 'C' (ITensor's own trigger for automatic fermionic handling)
    // and are exactly the ones ElectronSite defines, unlike the bare
    // "Cdag"/"C" the non-spinful four_correlation_tensor() above relies
    // on, which ElectronSite has no operator for at all. This is safe to
    // do only for this one, self-contained, always-freshly-built-AutoMPO
    // calculation -- it is not a change to the general Hamiltonian/MPO
    // pipeline (mo_terms.h), which still always receives pre-dressed
    // Python-level Jordan-Wigner terms, for consistency across backends.
    std::vector<std::complex<double>>
    four_correlation_tensor_spinful(MPS const& wf, bool accelerate=true) const
        {
        // The tuples that flip a spin change Sz, and their raw AutoMPO
        // aborts the process when Sz is conserved ("Index does not contain
        // given QN block"); an Nf sector alone is fine, and so is
        // four_correlation_tensor_fold in both.
        for (auto const& sq : sector_)
            if (sq.first=="Sz" || sq.first=="Ps" || sq.first=="Pb" || sq.first=="Nexc")
                throw std::invalid_argument(tinyformat::format(
                    "Chain::four_correlation_tensor_spinful (ctmode=\"full\") "
                    "does not support a sector that conserves a charge of the spin (%s); use "
                    "ctmode=\"fold\" (the default here)",sector_string()));
        int Ns = sites_.length(); // number of physical (Electron) sites
        int N = 2*Ns; // number of flat fermionic modes
        std::vector<std::complex<double>> out(N*N*N*N,0.0);
        auto idx = [N](int i,int j,int k,int l) { return ((i*N+j)*N+k)*N+l; };
        auto cdagname = [](int flat) { return (flat%2==0) ? "Cdagup" : "Cdagdn"; };
        auto cname    = [](int flat) { return (flat%2==0) ? "Cup" : "Cdn"; };
        auto site1based = [](int flat) { return flat/2+1; };
        auto build_mpo = [&](int i,int j,int k,int l)
            {
            auto ampo = AutoMPO(sites_);
            ampo += 1.0,cdagname(i),site1based(i),cname(j),site1based(j),
                        cdagname(k),site1based(k),cname(l),site1based(l);
            return toMPO(ampo);
            };
        if (accelerate)
            {
            for (int i=0;i<N;i++)
            for (int j=0;j<N;j++)
            for (int k=0;k<N;k++)
            for (int l=0;l<N;l++)
                {
                std::tuple<int,int,int,int> current{i,j,k,l};
                std::tuple<int,int,int,int> conjugate{l,k,j,i};
                if (current<=conjugate)
                    {
                    auto op = build_mpo(i,j,k,l);
                    auto c = innerC(wf,op,wf);
                    out[idx(i,j,k,l)] = c;
                    if (current!=conjugate) out[idx(l,k,j,i)] = std::conj(c);
                    }
                }
            }
        else
            {
            for (int i=0;i<N;i++)
            for (int j=0;j<N;j++)
            for (int k=0;k<N;k++)
            for (int l=0;l<N;l++)
                {
                auto op = build_mpo(i,j,k,l);
                auto c = innerC(wf,op,wf);
                out[idx(i,j,k,l)] = c;
                out[idx(l,k,j,i)] = std::conj(c);
                }
            }
        return out;
        }

    // Fast single-sweep four-point correlator tensor <Cdag_i C_j Cdag_k C_l>
    // for the plain (non-spinful) case, following the algorithmic idea of
    // ITensorCorrelators.jl (https://github.com/ITensor/ITensorCorrelators.jl):
    // instead of building and applying a fresh AutoMPO for every (i,j,k,l)
    // tuple independently (four_correlation_tensor() above -- O(N^4)
    // AutoMPO/MPO builds, each an O(N)-ish term compilation + MPO
    // compression + full inner-product sweep), reuse a single left-to-right
    // sweep's worth of partial contractions ("environments") across the
    // whole tensor.
    //
    // Scope: only the N(N-1)(N-2)(N-3) entries with i,j,k,l *pairwise
    // distinct* go through the fast sweep below; the O(N^3) entries with a
    // repeated index are handled separately at the tail of this function.
    // Repeats need same-site multi-operator products (e.g. Cdag_i C_i = N_i,
    // or Cdag_i Cdag_i = 0) that the sweep below -- keyed on four *strictly
    // increasing* site positions -- isn't built to produce. They used to
    // fall back to the per-tuple AutoMPO method of
    // four_correlation_tensor(), on the reasoning that a lower order of the
    // total work can afford a slower method; measured, that was backwards
    // (see the tail), and they are folded locally now.
    //
    // Algorithm, for four strictly increasing sites a<b<c<d: any assignment
    // of these to (i,j,k,l) is some permutation of which of
    // {Cdag_i,C_j,Cdag_k,C_l} sits at which of {a,b,c,d}. Reordering
    // fermionic operators from the abstract (i,j,k,l) order into the
    // physical site order a<b<c<d picks up a sign equal to the parity of
    // that permutation -- standard fermion anticommutation: swapping any two
    // operators at *different* sites flips the sign of the expectation
    // value, regardless of which specific operator types they are. The
    // value in site order is then obtained by threading a Jordan-Wigner "F"
    // (fermion parity) string through every *gap* site strictly between two
    // consecutively-applied operators, alternating: F in the first gap
    // (a,b) (one operator applied so far = odd), none in the second gap
    // (b,c) (two applied = even), F in the third gap (c,d) (three applied =
    // odd). This "odd/even by operator count" rule depends only on *how
    // many* operators have been swept past, not on which types they are, so
    // it is identical for all six possible Cdag/C type patterns at a given
    // (a,b,c,d) -- which is exactly what lets one (a,b,c,d) sweep serve
    // every (i,j,k,l) permutation that maps onto it. This mirrors
    // ITensorCorrelators.jl's add_operator_fermi (site-sorted operator
    // application plus a "par = 1-2*parity(sortperm(...))" sign correction),
    // specialized to a fixed 4-operator Cdag/C/Cdag/C string rather than
    // porting its fully generic n-operator/repeated-site recursion engine.
    //
    // Environment reuse: the nested loops over a<b<c<d each carry a
    // "running" environment extended by exactly one new site per loop step
    // (never rebuilt from scratch), so the O(N) cost of threading the
    // F-string through a gap is paid once per gap endpoint pair, not once
    // per (i,j,k,l) tuple -- turning the O(N^4) independent O(N)-cost MPO
    // builds of four_correlation_tensor() into O(N^4) total *cheap* local
    // tensor contractions (four O(N) nested loops, O(1) amortized work per
    // step, times a small constant from trying both Cdag/C at each of the
    // four operator sites). The two ends outside [a,d] use the standard
    // mixed-canonical-form shortcut instead of being folded in site by
    // site: psi.position(a) makes everything left of a collapse to an
    // identity on the bond just before a, and -- since d>a -- everything
    // right of d is *also* already right-orthonormal in that same gauge, so
    // it collapses too (delta on the bond just after d). The three
    // *interior* gaps do need an explicit per-site fold, since only one
    // side of the chain is canonical relative to the fixed orthogonality
    // center 'a' at a time.
    //
    // `accelerate` here only gates the O(N^3) repeated-
    // index entries below, unlike four_correlation_tensor()/
    // four_correlation_tensor_spinful() where it skips ~half of the
    // *dominant* per-tuple AutoMPO builds via the (i,j,k,l)<->(l,k,j,i)
    // conjugate-pair symmetry. There is no equivalent saving available in
    // the pairwise-distinct fast-sweep body above: its dominant cost is
    // the shared environment sweep across (a,b,c,d) and the six per-
    // pattern eltC() evaluations, both already paid once regardless of
    // how many of the (up to 24) output entries a given leaf value gets
    // scattered into, so skipping half of those *output writes* would not
    // skip any of the actual work -- confirmed directly (identical wall-
    // clock and identical results for accelerate=true vs false on the
    // dominant part). Don't read `accelerate=true` here as implying the
    // same roughly-2x win it gives four_correlation_tensor().
    std::vector<std::complex<double>>
    four_correlation_tensor_sweep(MPS const& wf, bool accelerate=true) const
        {
        int N = sites_.length();
        std::vector<std::complex<double>> out(N*N*N*N,0.0);
        auto idx = [N](int i,int j,int k,int l) { return ((i*N+j)*N+k)*N+l; };

        // Deliberately NOT renormalized (unlike reduced_dm()'s psi above):
        // four_correlation_tensor() computes the raw innerC(wf,op,wf) with
        // no enforced normalization, and the repeated-index fallback loop
        // below calls innerC(wf,...) on this same, unmodified wf -- both
        // must agree on that convention, or the two halves of one output
        // tensor would carry different, inconsistent overall scales for
        // any non-unit-norm wf (confirmed directly: an earlier version of
        // this method normalized psi here, which is harmless for an
        // already-unit-norm ground state but silently returned a tensor
        // scaled by 1/norm^4 on the pairwise-distinct entries against a
        // scaled-by-norm^2 fallback on the repeated-index entries for any
        // wf that wasn't already unit-normalized -- e.g. wf*c for any
        // scalar c). psi is still copied (not aliased) because position()
        // mutates its gauge in place.
        auto psi = wf;

        // Apply a single-site operator (by name; "" = no-op) to a ket
        // tensor and restore the standard unprimed physical-index
        // convention -- same idiom as apply_mpo()'s noPrime(TagSet("Site")).
        auto apply_local = [&](ITensor T, int site1based, std::string const& name) -> ITensor
            {
            if (name.empty()) return T;
            T = T*op(sites_,name,site1based);
            T.noPrime(TagSet("Site"));
            return T;
            };
        // Fold one more site into a running left environment: apply an
        // optional operator (or "F" for a plain JW-string gap site) to the
        // ket, then contract against the bra (Link-tagged indices primed,
        // so the physical/site index directly traces out for a bare fold
        // and threads through the operator otherwise) -- same pattern as
        // reduced_dm()'s trace sweep above.
        auto fold = [&](ITensor E, int site1based, bool applyF, std::string const& opname) -> ITensor
            {
            ITensor T = psi.A(site1based);
            if (applyF) T = apply_local(T,site1based,"F");
            T = apply_local(T,site1based,opname);
            T = (E ? E*T : T);
            return T*dag(prime(psi.A(site1based),TagSet("Link")));
            };

        // Every strictly increasing quadruple of sites (a,b,c,d) can be
        // assigned to (i,j,k,l) in 4! = 24 ways; precompute, once, the sign
        // and the "which rank supplies which of i,j,k,l" data for all 24 --
        // see the algorithm comment above for the sign rule. mask's bit r
        // (r=0..3, standing for a,b,c,d respectively) is set iff the
        // operator landing at that rank is Cdag-typed (i.e. came from slot
        // 0=i or slot 2=k of the original Cdag_i C_j Cdag_k C_l string).
        struct PermEntry { int mask; int irank,jrank,krank,lrank; int sign; };
        static const std::vector<PermEntry> perms = [] {
            std::vector<PermEntry> t;
            int p[4] = {0,1,2,3}; // p[rank] = which original slot (i,j,k,l) lands at that rank
            do {
                int inv[4]; for (int r=0;r<4;++r) inv[p[r]] = r; // inv[slot] = rank
                int inversions = 0;
                for (int x=0;x<4;++x) for (int y=x+1;y<4;++y) if (p[x]>p[y]) ++inversions;
                int mask = 0; for (int r=0;r<4;++r) if (p[r]%2==0) mask |= (1<<r);
                int sign = (inversions%2==0) ? 1 : -1;
                // Extra correction beyond plain reordering parity: of the
                // six weight-2 masks, only 5 (0b0101, Cdag,C,Cdag,C) and 10
                // (0b1010, C,Cdag,C,Cdag) strictly alternate type at every
                // rank; the other four (3,6,9,12, which all have at least
                // one pair of *adjacent same-type* operators) need one more
                // sign flip on top of the permutation parity above. This
                // isn't a plain fermion-anticommutation fact (that's fully
                // captured by `inversions` already, for genuinely distinct
                // sites): it traces back to the same "-1" that
                // jordanwigner.py's CC()/CdagCdag() carry but CdagC()/
                // CCdag() don't -- reordering two *same-type* operators
                // (Cdag,Cdag or C,C) into JW-string-canonical form takes one
                // extra local F/Adag or F/A anticommutation beyond what a
                // mixed Cdag,C pair needs. Confirmed empirically (not just
                // derived): every mask-3/6/9/12 entry disagreed with
                // four_correlation_tensor() by exactly this sign, for every
                // (a,b,c,d) and N tried, before this correction was added.
                if (mask!=5 && mask!=10) sign = -sign;
                t.push_back({mask,inv[0],inv[1],inv[2],inv[3],sign});
                } while (std::next_permutation(p,p+4));
            return t;
            }();

        for (int ai=0; ai<=N-4; ++ai)
            {
            int a = ai+1; // 1-indexed ITensor site
            psi.position(a);
            ITensor Lbase; // default-constructed = trivial "1" when a==1
            if (a>1)
                {
                auto ln = commonIndex(psi.A(a-1),psi.A(a));
                Lbase = delta(dag(prime(ln)),ln);
                }
            for (int opAi=0; opAi<2; ++opAi)
                {
                std::string opA = (opAi==0) ? "Cdag" : "C";
                ITensor La = fold(Lbase,a,false,opA);
                ITensor LabRunning = La; // extended incrementally as bi grows
                for (int bi=ai+1; bi<=N-3; ++bi)
                    {
                    int b = bi+1;
                    if (bi>ai+1) LabRunning = fold(LabRunning,b-1,true,""); // gap (a,b): 1 op so far -> F
                    for (int opBi=0; opBi<2; ++opBi)
                        {
                        std::string opB = (opBi==0) ? "Cdag" : "C";
                        ITensor Lab = fold(LabRunning,b,false,opB);
                        ITensor LabcRunning = Lab;
                        for (int ci=bi+1; ci<=N-2; ++ci)
                            {
                            int c = ci+1;
                            if (ci>bi+1) LabcRunning = fold(LabcRunning,c-1,false,""); // gap (b,c): 2 ops -> no F
                            for (int opCi=0; opCi<2; ++opCi)
                                {
                                std::string opC = (opCi==0) ? "Cdag" : "C";
                                ITensor Labc = fold(LabcRunning,c,false,opC);
                                ITensor LabcdRunning = Labc;
                                for (int di=ci+1; di<N; ++di)
                                    {
                                    int d = di+1;
                                    if (di>ci+1) LabcdRunning = fold(LabcdRunning,d-1,true,""); // gap (c,d): 3 ops -> F
                                    for (int opDi=0; opDi<2; ++opDi)
                                        {
                                        int mask = (opAi==0?1:0)|(opBi==0?2:0)|
                                                   (opCi==0?4:0)|(opDi==0?8:0);
                                        if (__builtin_popcount((unsigned)mask)!=2) continue; // not a Cdag,C,Cdag,C pattern
                                        std::string opD = (opDi==0) ? "Cdag" : "C";
                                        ITensor Labcd = fold(LabcdRunning,d,false,opD);
                                        if (d<N)
                                            {
                                            // the link as psi.A(d+1) holds it, so the
                                            // delta meets the ket's with the opposite
                                            // arrow (a QN sector aborted on A(d)'s)
                                            auto rn = commonIndex(psi.A(d+1),psi.A(d));
                                            Labcd = Labcd*delta(dag(prime(rn)),rn);
                                            }
                                        Cplx val = eltC(Labcd);
                                        int posArr[4] = {a-1,b-1,c-1,d-1}; // back to 0-indexed sites
                                        for (auto const& e : perms)
                                            {
                                            if (e.mask!=mask) continue;
                                            int i = posArr[e.irank], j = posArr[e.jrank],
                                                k = posArr[e.krank], l = posArr[e.lrank];
                                            out[idx(i,j,k,l)] = double(e.sign)*val;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

        // Repeated-index entries (not covered by the sweep above). These
        // used to go through the same per-tuple AutoMPO+toMPO+innerC method
        // as four_correlation_tensor(), on the reasoning that there are only
        // O(N^3) of them against the sweep's O(N^4) -- see the "subdominant"
        // wording this comment replaces. Measured, that is backwards: fewer
        // tuples times a far more expensive per-tuple cost dominates. On the
        // pure-Python twin of this method (pyitensor/chain.py, same
        // algorithm) the fallback was 96% of total runtime at N=12, and the
        // C++ ratio is the same shape -- an AutoMPO build plus a full-chain
        // innerC per tuple, against a handful of local contractions for a
        // whole (a,b,c,d) leaf.
        //
        // Every one of these operators is a product of four Cdag/C factors
        // on at most 3 distinct sites, i.e. *local*: there is no need to
        // compile an MPO over the whole chain and sweep it. Resolve it to
        // per-site operators once (Jordan-Wigner threading included) and
        // fold it over [mn,mx] only, reusing this method's own `fold`
        // pattern and the same mixed-canonical shortcut at both ends.
        //
        // The sign is the parity of the permutation that sorts the four
        // operators into site order (every pair at distinct sites
        // anticommutes; same-site pairs keep their relative order and
        // contribute nothing) -- NOT the `perms` table above, whose extra
        // mask-3/6/9/12 correction is specific to that table's own
        // strictly-increasing-site construction. Threading F by running
        // parity, as below, needs only the plain permutation parity;
        // verified directly against AutoMPO+toMPO+innerC on the Python side
        // over 67 tuples before being ported here.
        {
        struct Quad { int i,j,k,l; };
        std::vector<std::vector<Quad>> buckets(N);
        for (int i=0;i<N;i++)
        for (int j=0;j<N;j++)
        for (int k=0;k<N;k++)
        for (int l=0;l<N;l++)
            {
            bool distinct = (i!=j && i!=k && i!=l && j!=k && j!=l && k!=l);
            if (distinct) continue;
            std::tuple<int,int,int,int> current{i,j,k,l};
            std::tuple<int,int,int,int> conjugate{l,k,j,i};
            if (accelerate && current>conjugate) continue;
            int mn0 = std::min(std::min(i,j),std::min(k,l));
            buckets[mn0].push_back({i,j,k,l});
            }
        // Grouped by minimum site so one position() call serves each bucket.
        for (int mn0=0; mn0<N; ++mn0)
            {
            if (buckets[mn0].empty()) continue;
            int mn = mn0+1;
            psi.position(mn);
            for (auto const& q : buckets[mn0])
                {
                int i=q.i, j=q.j, k=q.k, l=q.l;
                int mx = std::max(std::max(i,j),std::max(k,l))+1;
                std::pair<std::string,int> factors[4] =
                    {{"Cdag",i+1},{"C",j+1},{"Cdag",k+1},{"C",l+1}};
                ITensor E;
                if (mn>1)
                    {
                    auto ln = commonIndex(psi.A(mn-1),psi.A(mn));
                    E = delta(dag(prime(ln)),ln);
                    }
                bool carry = false;
                for (int s=mn; s<=mx; ++s)
                    {
                    // Compose this site's factors in slot order, then the
                    // JW F if the running parity demands one. Both are
                    // appended on the RIGHT of the accumulated operator (F
                    // acts on the ket first, the earliest-slot factor last),
                    // matching what autompo.HTerm.resolve() produces.
                    //
                    // The ITensor idiom for that is `A*prime(M)`, NOT
                    // `M*prime(A)`: with op() returning (out=s', in=s),
                    // contracting M's *out* against prime(A)'s *in* yields
                    // A applied last, i.e. the reverse of what is wanted.
                    // Getting this backwards is not a subtle numerical
                    // effect -- it moved entries by ~0.86 against the
                    // (independently validated) pure-Python twin.
                    ITensor M; // default-constructed = identity, skip apply
                    int nhere = 0;
                    for (auto const& f : factors) if (f.second==s)
                        {
                        ++nhere;
                        auto A = op(sites_,f.first,s);
                        if (!M) M = A;
                        else { M = A*prime(M); M.mapPrime(2,1); }
                        }
                    bool odd = (nhere%2==1); // every Cdag/C factor is fermionic
                    if (carry != odd)
                        {
                        auto F = op(sites_,"F",s);
                        if (!M) M = F;
                        else { M = F*prime(M); M.mapPrime(2,1); }
                        }
                    carry = (carry != odd);
                    ITensor T = psi.A(s);
                    if (M) { T = T*M; T.noPrime(TagSet("Site")); }
                    E = (E ? E*T : T);
                    E = E*dag(prime(psi.A(s),TagSet("Link")));
                    }
                if (mx<N)
                    {
                    auto rn = commonIndex(psi.A(mx+1),psi.A(mx)); // arrow, as above
                    E = E*delta(dag(prime(rn)),rn);
                    }
                int ss[4] = {i,j,k,l};
                int inv = 0;
                for (int x=0;x<4;++x) for (int y=x+1;y<4;++y) if (ss[x]>ss[y]) ++inv;
                Cplx c = ((inv%2) ? -1.0 : 1.0)*eltC(E);
                out[idx(i,j,k,l)] = c;
                std::tuple<int,int,int,int> current{i,j,k,l};
                std::tuple<int,int,int,int> conjugate{l,k,j,i};
                if (!accelerate || current!=conjugate) out[idx(l,k,j,i)] = std::conj(c);
                }
            }
        }
        return out;
        }

    // <Cdag_i C_j Cdag_k C_l> over flat fermionic *modes*, by local operator
    // folds -- no AutoMPO/MPO is built for any tuple.
    //
    // `cdag_names[m]`/`cdag_sites[m]` (and the C pair) give the operator
    // name and 1-based site of mode m, so this covers a spinless chain
    // (mode == site, "Cdag"/"C") and a native spinful one (two modes per
    // ElectronSite, "Cdagup"/"Cup"/"Cdagdn"/"Cdn") with no flavor-aware
    // logic here: Jordan-Wigner threading comes from the site's own "F" and
    // running parity, exactly as AutoMPO's rewriteFermionic derives it.
    //
    // This is the port of pyitensor/chain.py's four_correlation_tensor_fold,
    // added because for native spinful sites the compiled backend only had
    // four_correlation_tensor_spinful -- a per-tuple AutoMPO build -- and
    // was measured 3.3x SLOWER than the pure-Python fold (5 sites: 2.56s vs
    // 0.77s). Algorithm, not language.
    //
    // The sign is the parity of the permutation sorting the four operators
    // into site order (see four_correlation_tensor_sweep's own note on why
    // that is the right rule here and its `perms` table is not).
    std::vector<std::complex<double>>
    four_correlation_tensor_fold(MPS const& wf,
                                 std::vector<std::string> const& cdag_names,
                                 std::vector<int> const& cdag_sites,
                                 std::vector<std::string> const& c_names,
                                 std::vector<int> const& c_sites,
                                 bool accelerate=true) const
        {
        int nm = int(c_names.size());
        if (int(cdag_names.size())!=nm || int(cdag_sites.size())!=nm
            || int(c_sites.size())!=nm)
            throw std::invalid_argument("four_correlation_tensor_fold: mode lists have different lengths");
        int N = sites_.length();
        std::vector<std::complex<double>> out(size_t(nm)*nm*nm*nm, 0.0);
        auto idx = [nm](int i,int j,int k,int l) { return ((size_t(i)*nm+j)*nm+k)*nm+l; };

        auto psi = wf;
        struct Quad { int i,j,k,l; };
        std::vector<std::vector<Quad>> buckets(N+1);
        for (int i=0;i<nm;i++)
        for (int j=0;j<nm;j++)
        for (int k=0;k<nm;k++)
        for (int l=0;l<nm;l++)
            {
            std::tuple<int,int,int,int> current{i,j,k,l}, conjugate{l,k,j,i};
            if (accelerate && current>conjugate) continue;
            int mn = std::min(std::min(cdag_sites[i],c_sites[j]),
                              std::min(cdag_sites[k],c_sites[l]));
            buckets[mn].push_back({i,j,k,l});
            }

        for (int mn=1; mn<=N; ++mn)
            {
            if (buckets[mn].empty()) continue;
            psi.position(mn);
            for (auto const& q : buckets[mn])
                {
                int i=q.i, j=q.j, k=q.k, l=q.l;
                std::pair<std::string,int> factors[4] = {
                    {cdag_names[i], cdag_sites[i]}, {c_names[j], c_sites[j]},
                    {cdag_names[k], cdag_sites[k]}, {c_names[l], c_sites[l]}};
                int mx = std::max(std::max(factors[0].second,factors[1].second),
                                  std::max(factors[2].second,factors[3].second));
                ITensor E;
                if (mn>1)
                    {
                    auto ln = commonIndex(psi.A(mn-1),psi.A(mn));
                    E = delta(dag(prime(ln)),ln);
                    }
                bool carry = false;
                for (int s=mn; s<=mx; ++s)
                    {
                    ITensor M;
                    int nhere = 0;
                    for (auto const& f : factors) if (f.second==s)
                        {
                        ++nhere;
                        auto A = op(sites_,f.first,s);
                        // append on the RIGHT: A*prime(M), see this file's
                        // four_correlation_tensor_sweep tail for why the
                        // opposite order silently applies them backwards
                        if (!M) M = A;
                        else { M = A*prime(M); M.mapPrime(2,1); }
                        }
                    bool odd = (nhere%2==1);
                    if (carry != odd)
                        {
                        auto F = op(sites_,"F",s);
                        if (!M) M = F;
                        else { M = F*prime(M); M.mapPrime(2,1); }
                        }
                    carry = (carry != odd);
                    ITensor T = psi.A(s);
                    if (M) { T = T*M; T.noPrime(TagSet("Site")); }
                    E = (E ? E*T : T);
                    E = E*dag(prime(psi.A(s),TagSet("Link")));
                    }
                if (mx<N)
                    {
                    auto rn = commonIndex(psi.A(mx+1),psi.A(mx)); // arrow, as above
                    E = E*delta(dag(prime(rn)),rn);
                    }
                int ss[4] = {factors[0].second,factors[1].second,
                             factors[2].second,factors[3].second};
                int inv=0;
                for (int x=0;x<4;++x) for (int y=x+1;y<4;++y) if (ss[x]>ss[y]) ++inv;
                Cplx c = ((inv%2)?-1.0:1.0)*eltC(E);
                out[idx(i,j,k,l)] = c;
                std::tuple<int,int,int,int> current{i,j,k,l}, conjugate{l,k,j,i};
                if (!accelerate || current!=conjugate) out[idx(l,k,j,i)] = std::conj(c);
                }
            }
        return out;
        }

    double
    kpm_doubling_gap() const { return kpm_doubling_gap_; }

    KPMResult
    kpm_dynamical_correlator(std::vector<MOTerm> const& terms_i,
                             std::vector<MOTerm> const& terms_j,
                             int kpmmaxm, double kpm_scale, bool kpm_accelerate,
                             int kpm_n_scale, double delta, double kpm_cutoff)
        {
        if (!have_H_) throw std::runtime_error("Chain::kpm_dynamical_correlator called before set_hamiltonian");
        if (!have_wf0_) gs_energy(); // ensure a ground state is available
        auto hs = scaled_hamiltonian(kpm_scale,delta);
        int n = kpm_polynomials_for_broadening(1.0/hs.scale,delta,kpm_n_scale);
        auto m1 = mpo_from_terms(terms_i);
        auto m2 = mpo_from_terms(terms_j);
        auto psi1 = apply_mpo(m1,wf0_,{"MaxDim",kpmmaxm,"Cutoff",kpm_cutoff});
        auto psi2 = apply_mpo(m2,wf0_,{"MaxDim",kpmmaxm,"Cutoff",kpm_cutoff});
        KPMResult out;
        out.moments = kpm_moments(hs.scaled_H,psi1,psi2,n,kpmmaxm,kpm_cutoff,kpm_accelerate);
        out.emin = hs.emin; out.emax = hs.emax; out.scale = hs.scale;
        out.num_polynomials = n;
        return out;
        }

    std::vector<std::complex<double>>
    general_kpm(std::vector<MOTerm> const& terms_x, MPS const& wfa, MPS const& wfb,
                int kpmmaxm, bool kpm_accelerate, int num_polynomials, double kpm_cutoff)
        {
        auto m = mpo_from_terms(terms_x);
        return kpm_moments(m,wfa,wfb,num_polynomials,kpmmaxm,kpm_cutoff,kpm_accelerate);
        }

    // general_kpm() with the energy filter on every vector, for a scaled H
    // on a window of the caller: the channels of kpmsector.py, whose
    // vectors live in another sector than the state of the chain
    std::vector<std::complex<double>>
    general_kpm_truncated(std::vector<MOTerm> const& terms_x, MPS const& wfa,
                MPS const& wfb, int kpmmaxm, bool kpm_accelerate,
                int num_polynomials, double kpm_cutoff, int trunc_dK,
                int trunc_nsweeps, double trunc_threshold)
        {
        auto m = mpo_from_terms(terms_x);
        return kpm_moments_truncated(m,wfa,wfb,num_polynomials,kpmmaxm,kpm_cutoff,
                                     kpm_accelerate,trunc_dK,trunc_nsweeps,
                                     trunc_threshold);
        }

    // Non-Hermitian KPM (port of NHKPM.jl, https://github.com/GUANGZECHEN/
    // NHKPM.jl, itself implementing the method of Phys. Rev. Lett. 130,
    // 100401): biorthogonal Chebyshev moments from a *coupled*
    // forward/adjoint recursion. A genuinely non-Hermitian scaled operator
    // hs=(z*Id-H)/E_max has no real spectrum, so the plain single-operator
    // Chebyshev recursion used by kpm_moments_full (valid only once H is
    // rescaled onto the real interval [-1,1]) doesn't apply; the reference
    // instead builds a second sequence (alpha) from hs_dag alongside the
    // usual Chebyshev-like vectors (vn) of hs, which makes vn a valid
    // expansion for the complex-shifted operator. terms_hs/terms_hs_dag
    // are hs and its conjugate transpose, built at the Python/
    // MultiOperator level (see nonhermitian/kpm.py) -- unlike ordinary
    // KPM, the expansion operator itself depends on the frequency z, so
    // this is called once per requested z rather than once for the whole
    // spectrum. wfa/wfb are the ket/bra-side states, already dressed by
    // whichever operators define the correlator. Returns mu_n, length n,
    // with mu_n[k] = <wfb|vn_{2k-1}> in the 1-based notation of the
    // reference (only the odd-order vn ever get dotted with wfb; see
    // nonhermitian/kpm.py's spec_from_moments_nh for the final
    // reconstruction, which is what actually needs those odd orders).
    std::vector<std::complex<double>>
    nhkpm_moments(std::vector<MOTerm> const& terms_hs,
                  std::vector<MOTerm> const& terms_hs_dag,
                  MPS const& wfa, MPS const& wfb,
                  int n, int kpmmaxm, double kpmcutoff,
                  bool symmetric=false) const
        {
        if (n<1) throw std::invalid_argument("Chain::nhkpm_moments: n must be >= 1");
        auto hs = mpo_from_terms(terms_hs);
        auto hsd = mpo_from_terms(terms_hs_dag);

        if (takes_state_sketch())
            {
            std::mt19937_64 rng(0);
            auto add = [&](std::vector<sketch::Term> const& t)
                { return compress_states(t,kpmmaxm,kpmcutoff,rng); };
            if (symmetric)
                {
                // hs^T = hs and wfb = c conj(wfa): all moments from the
                // vectors up to the order n (pyitensor/nhkpm.py, doubled)
                using cplx = std::complex<double>;
                auto product = [&](MPS const& x, MPS const& y)
                    { return innerC(conjugate(x),y); };
                cplx c = std::conj(product(wfb,wfa))/innerC(wfa,wfa);
                std::vector<cplx> mu(n);
                mu[0] = innerC(wfb,wfa);
                MPS t0 = wfa, t1 = add({{1.0,&hsd,&wfa}}), v0, v1 = wfa;
                for (int j=2;j<=n;j++)
                    {
                    auto op = (j%2==0) ? &hs : &hsd;
                    std::vector<sketch::Term> terms{{2.0,op,&v1}};
                    if (j%2==1) terms.push_back({2.0,nullptr,&t1});
                    if (j>2) terms.push_back({-1.0,nullptr,&v0});
                    MPS v = add(terms);
                    MPS t = add({{2.0,op,&t1},{-1.0,nullptr,&t0}});
                    v0 = v1; v1 = v;
                    t0 = t1; t1 = t;
                    if (j%2==1) mu[(j-1)/2] = innerC(wfb,v1);
                    if (2*j-1>n)
                        mu[j-1] = 2.0*c*(product(v1,t0)+product(t1,v0))-mu[0];
                    }
                return mu;
                }
            MPS a0 = add({{1.0,&hsd,&wfa}});
            MPS a1 = add({{2.0,&hs,&a0},{-1.0,nullptr,&wfa}});
            MPS v0 = wfa;
            MPS v1 = add({{2.0,&hs,&wfa}});
            std::vector<std::complex<double>> mu{innerC(wfb,v0)};
            for (int k=1;k<n;k++)
                {
                v0 = add({{2.0,nullptr,&a1},{2.0,&hsd,&v1},{-1.0,nullptr,&v0}});
                a0 = add({{2.0,&hsd,&a1},{-1.0,nullptr,&a0}});
                a1 = add({{2.0,&hs,&a0},{-1.0,nullptr,&a1}});
                v1 = add({{2.0,&hs,&v0},{-1.0,nullptr,&v1}});
                mu.push_back(innerC(wfb,v0));
                }
            return mu;
            }

        auto v = 1.0*wfa;
        auto alpha_prev2 = apply_mpo(hsd,v,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff}); // alpha[1]
        auto alpha_prev1 = sum_states(2.0*apply_mpo(hs,alpha_prev2,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff}),
                                -1.0*v,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff}); // alpha[2]

        auto vn_prev2 = 1.0*v; // vn[1]
        auto vn_prev1 = 2.0*apply_mpo(hs,vn_prev2,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff}); // vn[2]

        std::vector<std::complex<double>> mu;
        mu.reserve(n);
        mu.push_back(innerC(wfb,vn_prev2));
        for (int k=1;k<n;k++)
            {
            auto alpha_x = sum_states(2.0*apply_mpo(hsd,alpha_prev1,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff}),
                                -1.0*alpha_prev2,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff});
            auto alpha_y = sum_states(2.0*apply_mpo(hs,alpha_x,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff}),
                                -1.0*alpha_prev1,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff});
            auto t = sum_states(2.0*apply_mpo(hsd,vn_prev1,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff}),
                         -1.0*vn_prev2,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff});
            auto vn_x = sum_states(2.0*alpha_prev1,t,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff});
            auto vn_y = sum_states(2.0*apply_mpo(hs,vn_x,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff}),
                            -1.0*vn_prev1,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff});

            mu.push_back(innerC(wfb,vn_x));

            alpha_prev2 = alpha_x; alpha_prev1 = alpha_y;
            vn_prev2 = vn_x; vn_prev1 = vn_y;
            }
        return mu;
        }

    // KPM energy truncation (Holzner, Weichselbaum, McCulloch & von Delft,
    // "Chebyshev matrix product state approach for spectral functions",
    // PRB 83, 195115 (2011), Sec. III-B) -- native ITensor v3 port of
    // pyitensor/kpm_energy_truncation.py's energy_truncate(), wired in as
    // a wholly independent method from kpm_dynamical_correlator()/
    // kpm_moments_full()/kpm_moments_accelerated()/scaled_hamiltonian()
    // above: none of those are read or modified by any of what follows,
    // so the existing (always window~full-bandwidth-safe) KPM path is
    // completely unaffected.
    //
    // Why this exists: the KPM window Ws can be chosen much smaller than
    // the true many-body bandwidth W (Ws only needs to cover the
    // correlator's own, usually much narrower, spectral width), which is
    // what buys spectral resolution. But shrinking Ws makes it easy for
    // the rescaled Hamiltonian H' to have eigenstates with
    // |eigenvalue| > 1 -- outside the domain where Chebyshev polynomials
    // are bounded. Since the recursion is carried out via MPS
    // compression, not in H's eigenbasis, numerical noise alone is
    // enough to leak a little high-energy weight into a Chebyshev
    // vector, and since Chebyshev polynomials grow without bound outside
    // [-1,1], that weight blows up exponentially over subsequent
    // recursion steps -- check_kpm_moment() above only *detects* this
    // (aborts once moments diverge); the machinery below is the actual
    // fix, applied once per Chebyshev vector before it is used for a
    // moment or fed into the next recursion step.
    KPMResult
    kpm_dynamical_correlator_truncated(std::vector<MOTerm> const& terms_i,
                             std::vector<MOTerm> const& terms_j,
                             int kpmmaxm, double kpm_scale, bool kpm_accelerate,
                             int kpm_n_scale, double delta, double kpm_cutoff,
                             int trunc_dK, int trunc_nsweeps, double trunc_threshold)
        {
        if (!have_H_) throw std::runtime_error("Chain::kpm_dynamical_correlator_truncated called before set_hamiltonian");
        if (!have_wf0_) gs_energy(); // ensure a ground state is available
        auto hs = scaled_hamiltonian_gs_anchored(kpm_scale);
        int n = kpm_polynomials_for_broadening(1.0/hs.scale,delta,kpm_n_scale);
        auto m1 = mpo_from_terms(terms_i);
        auto m2 = mpo_from_terms(terms_j);
        auto psi1 = apply_mpo(m1,wf0_,{"MaxDim",kpmmaxm,"Cutoff",kpm_cutoff});
        auto psi2 = apply_mpo(m2,wf0_,{"MaxDim",kpmmaxm,"Cutoff",kpm_cutoff});
        KPMResult out;
        out.moments = kpm_moments_truncated(hs.scaled_H,psi1,psi2,n,kpmmaxm,kpm_cutoff,
                                             kpm_accelerate,trunc_dK,trunc_nsweeps,trunc_threshold);
        out.emin = hs.emin; out.emax = hs.emax; out.scale = hs.scale;
        out.num_polynomials = n;
        return out;
        }

    // Infinite DMRG (iDMRG): C++ port of pyitensor/idmrg.py's growing/
    // infinite-size algorithm (White 1992, with an n_uc-site unit cell)
    // -- see that module's own docstring for the full derivation and bug
    // history. It began as a line-for-line translation of its logic
    // (automaton construction, growth loop, local 2-site solve, HL/HR
    // extension), not an independent re-derivation, specifically to avoid
    // reintroducing bugs already found and fixed there.
    //
    // The port is kept deliberately in step with the Python side. Three
    // things pyitensor/idmrg.py gained after the first translation --
    // McCulloch's wavefunction prediction (_wavefunction_prediction) as
    // each micro-step's Krylov start, extraction of the converged unit
    // cell from a single micro-step's theta (_theta_cell/
    // _canonical_theta_cell, IDMRGResult.cell_list) rather than chaining
    // the per-micro-step factors this port snapshots as idmrg_U_, and a
    // per-site energy baseline subtracted from both growing environments
    // (_subtract_energy_baseline, the reference idmrg.h's
    // HL += -energy*IL, with the density adding the shift back) -- were
    // for a while absent here, which is why this comment used to declare
    // the two implementations non-equivalent. All three are ported now:
    // idmrg_wavefunction_prediction, idmrg_theta_cell +
    // ic_canonicalize_cell (idmrg_cell_), and
    // idmrg_subtract_energy_baseline respectively. With the unit cell in
    // hand, the static observables built on it are ported too --
    // idmrg_onsite_expectation/idmrg_two_point_correlator, plus
    // idmrg_local_excitation_gap over the stored final superblock -- so
    // this backend is no longer energy-density-only.
    //
    // What remains itensor_version="python"-only: local_excitation_gap's
    // `window>0` variant (pyitensor's own local_excitation_gap_windowed is
    // an explicit prototype rather than stable API) and the iMPS algebra
    // built on IDMRGResult (imps_overlap/apply_mpo/imps_sum/grow_by_mpo),
    // none of which infinitechain.py exposes for gs_method="idmrg"; the
    // VUMPS path above already covers the latter on this backend
    // (vumps_apply_mpo/vumps_imps_sum). See CLAUDE.md's mpscpp3 section.
    //
    // This Chain instance must be constructed with site_types = the
    // *n_uc-site unit cell* (not a full chain) -- infinitechain.py's
    // itensor_version=3 path does exactly this
    // (cppext.get_backend(3).Chain(self.site_types)), so sites_ here
    // directly serves as the unit cell's own SiteSet (sites_.si(p+1),
    // sites_.op(name,p+1) for p=0..n_uc-1), matching pyitensor's own
    // sites_uc = SiteX(site_types). n_uc = sites_.length().
    //
    // Scope, matching infinitechain.py's v1: Hermitian only (no
    // Hermiticity check here, same documented-but-unenforced precondition
    // gs_energy_generalized has for its own A), n_uc<=2 only (rejected
    // explicitly below -- see idmrg.py's own module docstring for why
    // n_uc>=3 needs a genuine redesign of the growth loop's sublattice
    // pairing). Fermionic terms ARE supported: idmrg_classify_terms
    // threads the Jordan-Wigner string itself (locally, between each
    // term's own two endpoints -- the terms arrive untransformed, see that
    // function's own comment), and idmrg_build_row propagates it along the
    // pending channel; a term with odd total fermion parity, whose string
    // could never close within the unit cell, is rejected there.
    //
    // On return, this Chain's own private snapshots are set: the growth
    // environments (have_idmrg_snapshot_, consumed by
    // td_dynamical_correlator_window's IBC window), the gauge-consistent
    // unit cell (have_idmrg_cell_, consumed by idmrg_onsite_expectation/
    // idmrg_two_point_correlator), and the final local superblock
    // (have_idmrg_superblock_, consumed by idmrg_local_excitation_gap) --
    // mirroring vumps_ground_state's own have_vumps_snapshot_ pattern.
    //
    // terms_intra/terms_inter: 1-based-site MOTerm lists in exactly
    // infinitechain.py's own h_intra/h_inter split (see
    // _canonicalize_hamiltonian), but shifted from that module's 0-based
    // MultiOperator.op site convention to this codebase's usual 1-based
    // AutoMPO/HTerm convention -- the Python-side caller does this shift
    // (a trivial +1 per site, no Jordan-Wigner transform, since idmrg.py
    // never uses MultiOperator's own global JW machinery -- it threads
    // fermionic strings itself per bond, not implemented here yet, see
    // above), mirroring MultiOperator.to_terms()'s own site-shift
    // convention (used by every *other* method in this file) without its
    // JW transform.
    //
    // Real ITensor v3 is *stricter* than pyitensor's own array-backed
    // ITensor reimplementation about Index identity: IndexSet::checkIndexSet()
    // throws ITError("Duplicate indices in index set") the instant a
    // tensor would carry the same Index object on two different axes --
    // exactly the construction idmrg.py's own W_bulk[p] persistent-tensor
    // design relies on for n_uc=1 (a single sublattice's left and right
    // automaton legs are literally the same Index there), and exactly
    // the root cause of that module's own worst bug (HL's and HR's own
    // mpo axes colliding across macro-iterations, see idmrg.py's
    // idmrg_ground_state comment). This port sidesteps the whole bug
    // class from the start rather than retrofitting a fix: it never
    // builds a persistent, reusable W_bulk[p] ITensor at all. Instead
    // idmrg_build_row precomputes each sublattice's channel-transition
    // content as a plain dense array (IdmrgAutomatonRow), and a fresh
    // ITensor is minted from that data -- with fresh Index objects on
    // every leg that needs independence -- every single time it's used,
    // both for the local-solve W_pL/W_pR and for the HL/HR extension
    // step's own re-minted mpo axis (idmrg_make_W/idmrg_make_W_start/
    // idmrg_make_W_end below), i.e. this port is built from the start
    // with the exact fix idmrg.py's own idmrg_ground_state() had to
    // retrofit after finding that collision, not a naive first attempt
    // at the naive (persistent-tensor) design.
    // White noise: how strong, and for how many macro-iterations -- see
    // idmrg_noisy_isometry and idmrg_local_solve's own start-vector
    // perturbation for what the two halves do, and
    // docs/known_issue_idmrg_product_state_collapse.md for the failure they
    // exist to break (a product state the growth loop cannot leave, returned
    // with converged=True in a fraction of a second).
    //
    // The schedule matters as much as the noise. Noise is OFF for the tail
    // of the run, for two independent reasons: the returned unit cell and
    // its Schmidt values are re-seeded every macro-iteration, so a clean
    // tail is what keeps <H_uc> = n_uc*e0 and the vev/correlator gauge
    // exact; and a perturbed state must never be what etol declares
    // converged, so the convergence test is suppressed entirely while noise
    // is active. That suppression also removes the "converged=True in 0 s"
    // pathology by construction: no run can now finish in fewer than
    // noise_iters+2 macro-iterations. Same values as pyitensor/idmrg.py's
    // own _NOISE_DEFAULT/_NOISE_ITERS.
    static constexpr double idmrg_noise_default_ = 1e-4;
    static constexpr int idmrg_noise_iters_ = 40;
    static constexpr int idmrg_noise_tail_ = 6;

    IdmrgResult
    idmrg_ground_state(std::vector<MOTerm> const& terms_intra,
                        std::vector<MOTerm> const& terms_inter,
                        int maxm, double cutoff, int maxiter, double etol,
                        int krylovdim, int restarts,
                        double noise = idmrg_noise_default_,
                        int noise_iters = idmrg_noise_iters_)
        {
        reject_sector("idmrg_ground_state"); // dense environments/unit cell below
        int n_uc = sites_.length();
        if (n_uc>2)
            throw std::invalid_argument("Chain::idmrg_ground_state: n_uc>2 "
                  "is not supported yet (see this method's own comment)");
        if (maxiter<2)
            throw std::invalid_argument("Chain::idmrg_ground_state: maxiter "
                  "must be >= 2 (energy density is a finite difference "
                  "between two macro-iterations)");

        std::vector<IdmrgOnsite> onsite;
        std::vector<IdmrgBond> bonds;
        idmrg_classify_terms(terms_intra,terms_inter,n_uc,onsite,bonds);

        std::vector<std::vector<IdmrgChan>> chans(n_uc);
        for (int p=0;p<n_uc;++p) chans[p] = idmrg_channels_at(bonds,n_uc,p);

        std::vector<IdmrgAutomatonRow> rows;
        rows.reserve(n_uc);
        for (int p=0;p<n_uc;++p)
            rows.push_back(idmrg_build_row(p,n_uc,bonds,onsite,
                                            chans[p],chans[(p+1)%n_uc]));

        ITensor HL, HR; // default-constructed = "None" (see this file's
                        // own porting-notes comment on ITensor's explicit
                        // operator bool())
        Index HL_bra, HL_ket, HR_bra, HR_ket, HL_mpo, HR_mpo;
        bool have_HL_ket=false, have_HR_ket=false;

        double energy = 0.0;
        bool have_prev_energy=false, have_prev_density=false;
        double prev_energy=0.0, prev_density=0.0;
        bool converged=false;
        int macro_iter=0;

        // Per-site energy baseline subtracted from BOTH growing
        // environments every micro-step (idmrg_subtract_energy_baseline),
        // latched once as soon as a density estimate exists and never
        // revised afterwards -- see the density computation at the bottom
        // of the macro-iteration loop for why constancy matters, and
        // idmrg_subtract_energy_baseline's own comment for why the
        // baseline is needed at all. 0.0 means "not latched yet".
        double eshift = 0.0;

        // The last density actually computed, kept separately from
        // prev_density (which the baseline latch below deliberately
        // discards along with prev_energy, since both were measured
        // against un-shifted environments). pyitensor/idmrg.py returns its
        // own prev_density directly and therefore reports None in the one
        // edge case where maxiter runs out on exactly the latching
        // iteration; this port reports the best estimate it actually has
        // instead, which agrees with Python in every other case.
        double report_density = 0.0;
        bool have_report_density = false;

        // The *immediately preceding* micro-step's own SVD factors, as
        // dense (chi_l,d,chi_r) arrays plus their singular values -- the
        // raw material of McCulloch's wavefunction prediction (see
        // idmrg_wavefunction_prediction). `s_prev` lags one step further
        // behind still, since it is the bond matrix the prediction has to
        // invert. Deliberately NOT indexed by mstep: the prediction reads
        // the step whose bond bases the current local problem actually
        // lives in, which is always the one just executed.
        std::vector<Cplx> last_U, last_V;
        int last_Ul=0, last_Ud=0, last_Ur=0, last_Vl=0, last_Vd=0, last_Vr=0;
        std::vector<double> last_S, prev_S;
        bool have_last_S=false, have_prev_S=false, have_last_UV=false;

        // (U, S, V, lambda_outer) of the last executed macro-iteration's
        // own FIRST micro-step, kept as dense arrays -- turned into the
        // gauge-consistent 2-site unit cell (idmrg_theta_cell) once, after
        // the loop, exactly as pyitensor/idmrg.py's own cell_seed is (its
        // re-gauging step is an eigendecomposition of a chi^2 x chi^2
        // transfer matrix, far too expensive to pay every macro-iteration).
        std::vector<Cplx> seed_U, seed_V;
        int seed_Ul=0, seed_Ud=0, seed_Ur=0, seed_Vl=0, seed_Vd=0, seed_Vr=0;
        std::vector<double> seed_S, seed_lam_outer;
        bool have_cell_seed=false;

        // Per-sublattice converged ket tensor (idmrg_U_[p_L]=U, set every
        // mstep -- overwritten every macro-iteration, so it holds the
        // *last executed* macro-iteration's own tensors once the loop
        // exits) plus the natural (left,right) Link Index each one carries
        // as solved -- td_dynamical_correlator_window()'s own window
        // builder needs these explicitly (see this method's own snapshot
        // comment below) rather than re-deriving them from tags, since two
        // Link-tagged indices (the "old"/already-absorbed one and the
        // freshly minted SVD bond) would otherwise be ambiguous to tell
        // apart after the fact.
        std::vector<ITensor> snap_U(n_uc);
        std::vector<Index> snap_U_left(n_uc), snap_U_right(n_uc);
        // Snapshot of (HL,HL_bra,HL_ket,HL_mpo,HR,HR_bra,HR_ket,HR_mpo) as
        // they stand *before* each macro-iteration's own mstep loop
        // mutates them -- overwritten every macro-iteration, so whatever
        // it holds once the loop exits is exactly the environment entering
        // the *last executed* macro-iteration, consistent by construction
        // with that same macro-iteration's own snap_U (U_list[0]'s own
        // left leg is exactly this snapshot's HL_ket, since mstep=0 always
        // solves against whatever HL/HL_ket stood at this snapshot point)
        // -- direct C++ port of pyitensor/idmrg.py's own
        // env_window_boundary, see idmrg_ground_state's own module-level
        // comment there for the full derivation. maxiter>=2 (checked
        // above) guarantees the loop always fully executes macro_iter=0
        // before density (hence any possible break) is even computable, so
        // by the time any snapshot below is taken from the *last executed*
        // macro-iteration, HL/HR are never still "None" -- unlike
        // pyitensor's own env_window_boundary (which starts at `(None,)*8`
        // and can in principle be returned as such if maxiter's own
        // minimum were ever bypassed), this port's snap_have_HL_/
        // snap_have_HR_ are therefore always true by the time they are
        // read after the loop, kept as explicit bools anyway for
        // documentation/defense-in-depth rather than assumed silently.
        ITensor snap_HL, snap_HR;
        Index snap_HL_bra, snap_HL_ket, snap_HL_mpo;
        Index snap_HR_bra, snap_HR_ket, snap_HR_mpo;
        bool snap_have_HL=false, snap_have_HR=false;

        // prev_local[mstep]: the flattened local ground vector produced at
        // this unit-cell position by the *previous* macro-iteration,
        // threaded back in as the next macro-iteration's own Arnoldi warm
        // start -- direct C++ port of pyitensor/idmrg.py's own prev_local
        // (see idmrg_local_solve's own comment for why this is not
        // cosmetic). Persists across macro-iterations (declared outside
        // the loop below), starts empty (no warm start available yet).
        std::vector<std::vector<Cplx>> prev_local(n_uc);

        // The last two macro-iterations are always clean, and a run
        // converges only on the second clean one in a row: the unit cell
        // sits between the bonds of the iteration before it, and the two
        // factors of a noisy split can be cut to different dimensions.
        int noise_left = 0, noise_spent = 0;
        double noise_now = 0.0;
        for (macro_iter=0; macro_iter<maxiter; ++macro_iter)
            {
            double noise_before = noise_now;
            noise_now = (noise_left>0 && noise_spent<noise_iters
                         && macro_iter<maxiter-2) ? noise : 0.0;
            if (noise_now > 0.0) ++noise_spent;
            bool product_this_iter = true;
            snap_HL=HL; snap_HL_bra=HL_bra; snap_HL_ket=HL_ket; snap_HL_mpo=HL_mpo;
            snap_HR=HR; snap_HR_bra=HR_bra; snap_HR_ket=HR_ket; snap_HR_mpo=HR_mpo;
            snap_have_HL=bool(HL); snap_have_HR=bool(HR);
            for (int mstep=0; mstep<n_uc; ++mstep)
                {
                int p_L = mstep;
                int p_R = n_uc-1-mstep;
                bool first_step = (macro_iter==0 && mstep==0);
                bool same_phys = (p_L==p_R);

                Index phys_L_in = sites_.si(p_L+1);
                Index phys_L_out = prime(phys_L_in);
                Index phys_R_in = same_phys ? sim(sites_.si(p_R+1)) : sites_.si(p_R+1);
                Index phys_R_out = prime(phys_R_in);

                // Crossing bond between W_pL and W_pR within *this*
                // micro-step's own local solve -- guaranteed the same
                // dimension on both sides since n_uc<=2 keeps
                // (p_L+1)%n_uc == p_R (see this method's own comment on
                // why n_uc>=3 breaks this pairing). link_tag is a
                // function-local static (see arnoldi_smallest_real's own
                // comment on why): avoids re-parsing "Link" into a
                // TagSet on every micro-step.
                static const TagSet link_tag("Link");
                Index cross_idx = Index(rows[p_L].right_n,link_tag);

                ITensor W_pL, W_pR;
                if (first_step)
                    {
                    W_pL = idmrg_make_W_start(rows[p_L],cross_idx,phys_L_in,phys_L_out);
                    W_pR = idmrg_make_W_end(rows[p_R],cross_idx,phys_R_in,phys_R_out);
                    }
                else
                    {
                    W_pL = idmrg_make_W(rows[p_L],HL_mpo,cross_idx,phys_L_in,phys_L_out);
                    W_pR = idmrg_make_W(rows[p_R],cross_idx,HR_mpo,phys_R_in,phys_R_out);
                    }

                // McCulloch's wavefunction prediction: the previous
                // micro-step's converged state translated into *this*
                // step's enlarged bond bases (idmrg_wavefunction_
                // prediction). Falls back to prev_local[mstep] -- the
                // plain same-position reuse this port had before the
                // prediction existed -- and, inside idmrg_local_solve,
                // to a fresh random vector, for the early micro-steps
                // where the previous step's shapes don't line up yet.
                std::vector<Cplx> x0_warm;
                if (have_last_UV && have_last_S && have_prev_S)
                    x0_warm = idmrg_wavefunction_prediction(
                        last_S,last_V,last_Vl,last_Vd,last_Vr,
                        prev_S,last_U,last_Ul,last_Ud,last_Ur,
                        have_HL_ket ? dim(HL_ket) : 0, dim(phys_L_in),
                        dim(phys_R_in), have_HR_ket ? dim(HR_ket) : 0);
                if (x0_warm.empty()) x0_warm = prev_local[mstep];

                auto [energy_here,U,V,new_bond_u,new_bond_v,theta_flat,svals,theta,purity] =
                    idmrg_local_solve(
                        HL,W_pL,phys_L_in,W_pR,phys_R_in,HR,
                        HL_bra,HL_ket,have_HL_ket,HR_bra,HR_ket,have_HR_ket,
                        cutoff,maxm,krylovdim,restarts,x0_warm,noise_now);
                energy = energy_here;
                if (!theta_flat.empty()) prev_local[mstep] = std::move(theta_flat);
                // A product state at ANY micro-step is enough to keep the
                // noise armed: that is the trap (see idmrg_noisy_isometry).
                if (!(purity > 1.0-1e-10)) product_this_iter = false;

                // The raw ingredients of *this* micro-step's own 2-site
                // local eigenproblem, captured before the extend step
                // below mutates HL/HR -- overwritten every micro-step, so
                // what survives the loop is the final one actually run.
                // Kept so idmrg_local_excitation_gap() can re-diagonalize
                // that same effective Hamiltonian for its second-lowest
                // eigenpair without rerunning the growing algorithm; C++
                // analogue of pyitensor/idmrg.py's own last_superblock/
                // IDMRGResult.local_superblock.
                idmrg_sb_HL_ = HL; idmrg_sb_HL_bra_ = HL_bra; idmrg_sb_HL_ket_ = HL_ket;
                idmrg_sb_have_HL_ket_ = have_HL_ket;
                idmrg_sb_HR_ = HR; idmrg_sb_HR_bra_ = HR_bra; idmrg_sb_HR_ket_ = HR_ket;
                idmrg_sb_have_HR_ket_ = have_HR_ket;
                idmrg_sb_W_pL_ = W_pL; idmrg_sb_phys_L_ = phys_L_in;
                idmrg_sb_W_pR_ = W_pR; idmrg_sb_phys_R_ = phys_R_in;
                idmrg_sb_theta_ = theta; idmrg_sb_energy_ = energy_here;
                have_idmrg_superblock_ = true;

                // Carry this step's SVD factors forward for the next
                // step's prediction, and -- at mstep 0 -- stash the raw
                // ingredients of the gauge-consistent unit cell. `last_S`
                // is still the *previous* micro-step's center matrix at
                // this point, which is exactly the lambda_o on this
                // theta's own outer bond (see idmrg_theta_cell).
                auto U_lpr = idmrg_svd_factor_lpr(U,HL_ket,have_HL_ket,
                                                   phys_L_in,new_bond_u,true);
                auto V_lpr = idmrg_svd_factor_lpr(V,new_bond_v,true,
                                                   phys_R_in,HR_ket,have_HR_ket);
                int Ul = have_HL_ket ? dim(HL_ket) : 1, Ud = dim(phys_L_in), Ur = dim(new_bond_u);
                int Vl = dim(new_bond_v), Vd = dim(phys_R_in), Vr = have_HR_ket ? dim(HR_ket) : 1;
                if (mstep==0 && have_last_S)
                    {
                    seed_U = U_lpr; seed_Ul=Ul; seed_Ud=Ud; seed_Ur=Ur;
                    seed_V = V_lpr; seed_Vl=Vl; seed_Vd=Vd; seed_Vr=Vr;
                    seed_S = svals; seed_lam_outer = last_S;
                    have_cell_seed = true;
                    }
                prev_S = last_S; have_prev_S = have_last_S;
                last_S = svals; have_last_S = true;
                last_U = std::move(U_lpr); last_Ul=Ul; last_Ud=Ud; last_Ur=Ur;
                last_V = std::move(V_lpr); last_Vl=Vl; last_Vd=Vd; last_Vr=Vr;
                have_last_UV = true;

                Index left_ket_old = HL_ket; bool have_left_ket_old = have_HL_ket;
                Index right_ket_old = HR_ket; bool have_right_ket_old = have_HR_ket;

                // Fresh, independently-minted mpo-axis identities for the
                // *extend* step only (not used in the solve above, so
                // this doesn't disturb the W_pL/W_pR crossing bond the
                // solve just relied on) -- guarantees the new HL's and
                // HR's own mpo axes can never collide with each other or
                // with a future reuse of rows[p], regardless of how
                // small n_uc is (see this method's own top comment).
                Index new_HL_mpo = sim(cross_idx);
                ITensor W_pL_ext = replaceInds(W_pL,{cross_idx},{new_HL_mpo});
                Index new_HR_mpo = sim(cross_idx);
                ITensor W_pR_ext = replaceInds(W_pR,{cross_idx},{new_HR_mpo});

                bool have_HL = bool(HL), have_HR = bool(HR);
                auto [newHL,newHL_bra] = idmrg_extend_HL(
                    HL,HL_bra,have_HL,W_pL_ext,U,
                    left_ket_old,have_left_ket_old,new_bond_u);
                HL = newHL; HL_bra = newHL_bra;
                HL_ket = new_bond_u; have_HL_ket = true;

                auto [newHR,newHR_bra] = idmrg_extend_HR(
                    HR,HR_bra,have_HR,W_pR_ext,V,
                    right_ket_old,have_right_ket_old,new_bond_v);
                HR = newHR; HR_bra = newHR_bra;
                HR_ket = new_bond_v; have_HR_ket = true;

                HL_mpo = new_HL_mpo;
                HR_mpo = new_HR_mpo;

                if (eshift != 0.0)
                    {
                    // Channel 0 is "S" and channel 1 is "F" in every
                    // chans[p] (idmrg_channels_at builds them in that
                    // order), so these indices are the same for both
                    // environments -- only their roles swap.
                    HL = idmrg_subtract_energy_baseline(HL,HL_mpo,1,0,eshift);
                    HR = idmrg_subtract_energy_baseline(HR,HR_mpo,0,1,eshift);
                    }

                snap_U[p_L] = U; snap_U_left[p_L] = left_ket_old; snap_U_right[p_L] = new_bond_u;
                }

            // Each micro-step subtracted `eshift` from both environments,
            // i.e. 2*n_uc*eshift per macro-iteration, so add it back to
            // recover the true density. Exact as long as `eshift` was
            // constant across the two macro-iterations being differenced,
            // which is why it is latched once and never revised (below).
            bool have_density = have_prev_energy;
            double density = have_density ? (energy-prev_energy)/(2.0*n_uc)+eshift : 0.0;
            if (verbose_)
                println("idmrg macro-iter ",macro_iter,": E=",energy,
                        " density=",(have_density?density:0.0));
            // Demand-driven schedule: arm the noise whenever the state is
            // still a product state, and let it run for a few further
            // macro-iterations after that clears, so it does not switch off
            // the instant the basis opens and let the state fall straight
            // back. A healthy (already entangled) model never arms it at
            // all, and so is bit-for-bit unaffected.
            if (product_this_iter) noise_left = idmrg_noise_tail_;
            else if (noise_left>0) --noise_left;

            if (have_density && have_prev_density && noise_now==0.0 &&
                noise_before==0.0 &&
                std::abs(density-prev_density)<etol)
                converged = true;
            prev_energy = energy; have_prev_energy = true;
            if (have_density)
                {
                prev_density = density; have_prev_density = true;
                report_density = density; have_report_density = true;
                }
            if (converged) break;
            if (eshift == 0.0 && have_density)
                {
                // Latch the baseline once, as soon as there is an estimate
                // to use. prev_energy is dropped in the same breath: it was
                // measured against un-shifted environments, so differencing
                // the next iteration's energy against it would report the
                // transient rather than a density. One macro-iteration is
                // given up doing so.
                eshift = density;
                have_prev_energy = false; have_prev_density = false;
                prev_energy = 0.0; prev_density = 0.0;
                }
            }

        IdmrgResult out;
        out.density = have_report_density ? report_density : prev_density;
        out.converged = converged;
        // C++'s own for-loop increments macro_iter to maxiter itself (not
        // maxiter-1) before the loop condition fails and exits, unlike
        // Python's "for macro_iter in range(maxiter)" whose loop variable
        // retains its *last-assigned* value (maxiter-1) when not broken
        // out of early -- min() here reconciles the two conventions so
        // niter_done matches Python's own idmrg_ground_state exactly in
        // both the converged (break, macro_iter<maxiter) and
        // ran-to-completion (macro_iter==maxiter) cases.
        out.niter_done = std::min(macro_iter+1,maxiter);

        idmrg_n_uc_ = n_uc;
        idmrg_rows_ = rows;
        idmrg_U_ = snap_U;
        idmrg_U_left_ = snap_U_left;
        idmrg_U_right_ = snap_U_right;
        idmrg_HL_ = snap_HL; idmrg_HL_bra_ = snap_HL_bra;
        idmrg_HL_ket_ = snap_HL_ket; idmrg_HL_mpo_ = snap_HL_mpo;
        idmrg_HR_ = snap_HR; idmrg_HR_bra_ = snap_HR_bra;
        idmrg_HR_ket_ = snap_HR_ket; idmrg_HR_mpo_ = snap_HR_mpo;
        idmrg_have_HL_ = snap_have_HL; idmrg_have_HR_ = snap_have_HR;
        have_idmrg_snapshot_ = true;

        // The gauge-consistent 2-site unit cell every static observable on
        // this backend tiles (idmrg_onsite_expectation/
        // idmrg_two_point_correlator below, and
        // td_dynamical_correlator_window's own connected background) --
        // extracted once here, from the last executed macro-iteration's own
        // first micro-step, exactly as pyitensor/idmrg.py does. The cell is
        // always 2 sites: for n_uc=1 that is two repeats of the one-site
        // cell, for n_uc=2 exactly one unit cell (theta's own two sites are
        // sublattices p_L=0 and p_R=1 at micro-step 0). Either way cell
        // position k carries sublattice k%n_uc.
        have_idmrg_cell_ = false;
        ic_cache_valid_ = false;
        ic_chis_.clear(); ic_rho_after_.clear(); ic_l_before_.clear();
        idmrg_cell_.clear(); idmrg_cell_l_.clear();
        idmrg_cell_d_.clear(); idmrg_cell_r_.clear();
        have_idmrg_cell_raw_ = false;
        iw_cache_valid_ = false;
        iw_chis_.clear(); iw_rho_after_.clear(); iw_l_before_.clear();
        idmrg_cell_raw_.clear(); idmrg_cell_raw_l_.clear();
        idmrg_cell_raw_d_.clear(); idmrg_cell_raw_r_.clear();
        idmrg_cell_s_.clear(); idmrg_cell_raw_s_.clear();
        if (have_cell_seed)
            {
            std::vector<Cplx> a1, a2;
            if (idmrg_theta_cell(seed_U,seed_Ul,seed_Ud,seed_Ur,seed_S,
                                  seed_V,seed_Vl,seed_Vd,seed_Vr,
                                  seed_lam_outer,a1,a2))
                {
                idmrg_cell_ = {std::move(a1),std::move(a2)};
                idmrg_cell_l_ = {seed_Ul,seed_Vl};
                idmrg_cell_d_ = {seed_Ud,seed_Vd};
                idmrg_cell_r_ = {seed_Ur,seed_Vr};
                // Keep the raw cell BEFORE ic_canonicalize_cell mutates it
                // in place -- the window tiles this one, see
                // idmrg_cell_raw_'s own declaration.
                idmrg_cell_raw_ = idmrg_cell_;
                idmrg_cell_raw_l_ = idmrg_cell_l_;
                idmrg_cell_raw_d_ = idmrg_cell_d_;
                idmrg_cell_raw_r_ = idmrg_cell_r_;
                have_idmrg_cell_raw_ = true;
                idmrg_cell_s_ = idmrg_cell_raw_s_ = seed_lam_outer;
                ic_canonicalize_cell(idmrg_cell_,idmrg_cell_l_,
                                      idmrg_cell_d_,idmrg_cell_r_,
                                      idmrg_cell_s_);
                have_idmrg_cell_ = true;
                }
            }

        return out;
        }

    // The gauge-consistent cell as plain arrays, for the Python layer (the
    // iMPS algebra and the correlation length run there on both backends):
    // position k is a row-major (l,d,r) tensor of shape idmrg_cell_shape(k).
    int
    idmrg_cell_size() const
        {
        ic_require_cell("idmrg_get_cell");
        return (int)idmrg_cell_.size();
        }
    // The Schmidt values of its outer bond, empty where they are not known.
    std::vector<double>
    idmrg_cell_schmidt() const { return idmrg_cell_s_; }
    std::vector<int>
    idmrg_cell_shape(int k) const
        { return {idmrg_cell_l_.at(k),idmrg_cell_d_.at(k),idmrg_cell_r_.at(k)}; }
    std::vector<Cplx> const&
    idmrg_cell_tensor(int k) const { return idmrg_cell_.at(k); }

    // Holds an externally built cell in place of a solved one, so that
    // idmrg_onsite_expectation/idmrg_two_point_correlator read it. Position
    // k carries sublattice k % (number of sites). The solver's environments
    // are not touched: only the static readers see this cell.
    void
    idmrg_load_cell(std::vector<std::vector<Cplx>> const& cell,
                    std::vector<std::vector<int>> const& shapes,
                    std::vector<double> const& schmidt = {})
        {
        int n = (int)cell.size(), n_uc = sites_.length();
        if (n==0 || n%n_uc!=0 || shapes.size()!=cell.size())
            throw ITError("Chain::idmrg_load_cell: the cell must hold a "
                           "multiple of the unit cell");
        for (int k=0;k<n;++k)
            {
            auto const& sh = shapes[k];
            if (sh.size()!=3 || sh[1]!=dim(sites_.si(k%n_uc+1))
                || sh[2]!=shapes[(k+1)%n].at(0)
                || (size_t)sh[0]*sh[1]*sh[2]!=cell[k].size())
                throw ITError("Chain::idmrg_load_cell: tensor "+
                               std::to_string(k)+" does not fit the cell");
            }
        idmrg_cell_ = cell;
        idmrg_cell_l_.clear(); idmrg_cell_d_.clear(); idmrg_cell_r_.clear();
        for (auto const& sh : shapes)
            {
            idmrg_cell_l_.push_back(sh[0]);
            idmrg_cell_d_.push_back(sh[1]);
            idmrg_cell_r_.push_back(sh[2]);
            }
        idmrg_cell_s_ = schmidt;
        idmrg_n_uc_ = n_uc;
        ic_cache_valid_ = false;
        have_idmrg_cell_ = true;
        }

    // The last two-site superblock of the growth loop as plain arrays, the
    // input of pyitensor/idmrg.py's local_excitation_gap_windowed:
    // HL(mpo,bra,ket), WL(l,in,out,r), WR(l,in,out,r), HR(mpo,bra,ket), each
    // with its shape. Every W here is a bulk one, since maxiter >= 2.
    struct DenseTensor { std::vector<int> shape; std::vector<Cplx> data; };
    std::vector<DenseTensor>
    idmrg_superblock() const
        {
        if (!have_idmrg_superblock_ || !idmrg_sb_HL_ || !idmrg_sb_HR_
            || !idmrg_sb_have_HL_ket_ || !idmrg_sb_have_HR_ket_)
            throw ITError("Chain::idmrg_superblock: no superblock with an "
                           "environment on both sides (call "
                           "idmrg_ground_state first)");
        auto other = [](ITensor const& T, std::vector<Index> const& known)
            {
            for (auto const& i : inds(T))
                {
                bool hit = false;
                for (auto const& k : known) if (i==k) hit = true;
                if (!hit) return i;
                }
            throw ITError("Chain::idmrg_superblock: a tensor has no MPO leg");
            };
        auto dense = [](ITensor const& T, std::vector<Index> const& order)
            {
            DenseTensor out;
            size_t n = 1;
            for (auto const& i : order)
                { out.shape.push_back(dim(i)); n *= (size_t)dim(i); }
            out.data.assign(n,Cplx(0,0));
            std::vector<IndexVal> iv(order.size());
            for (size_t f=0;f<n;++f)
                {
                size_t x = f;
                for (int a=(int)order.size()-1;a>=0;--a)
                    { iv[a] = order[a](int(x%dim(order[a]))+1); x /= dim(order[a]); }
                out.data[f] = eltC(T,iv);
                }
            return out;
            };
        Index pL = idmrg_sb_phys_L_, pR = idmrg_sb_phys_R_;
        Index mL = other(idmrg_sb_HL_,{idmrg_sb_HL_bra_,idmrg_sb_HL_ket_});
        Index mR = other(idmrg_sb_HR_,{idmrg_sb_HR_bra_,idmrg_sb_HR_ket_});
        Index mC = other(idmrg_sb_W_pL_,{mL,pL,prime(pL)});
        return {dense(idmrg_sb_HL_,{mL,idmrg_sb_HL_bra_,idmrg_sb_HL_ket_}),
                dense(idmrg_sb_W_pL_,{mL,pL,prime(pL),mC}),
                dense(idmrg_sb_W_pR_,{mC,pR,prime(pR),mR}),
                dense(idmrg_sb_HR_,{mR,idmrg_sb_HR_bra_,idmrg_sb_HR_ket_})};
        }

    // <opname> at position p (0..n_cell-1) of the tiled cell of a converged
    // idmrg_ground_state()'s infinite chain -- C++ port of
    // pyitensor/idmrg.py's own onsite_expectation, tiling the
    // gauge-consistent unit cell idmrg_theta_cell extracted (see that
    // function's docstring for why the per-micro-step idmrg_U_ chain
    // cannot be tiled instead: doing so put <Sz> at -0.13 against an exact
    // 0 on the XX chain).
    Cplx
    idmrg_onsite_expectation(std::string const& opname, int p) const
        {
        ic_require_cell("idmrg_onsite_expectation");
        int n_uc = idmrg_n_uc_, n_cell = (int)idmrg_cell_.size();
        if (p<0 || p>=n_cell)
            throw ITError("Chain::idmrg_onsite_expectation: p must be in 0.."+
                           std::to_string(n_cell-1)+" (positions of the tiled cell), got "+std::to_string(p));
        ic_build_cache();
        auto const& chis = ic_chis_;
        auto const& A = idmrg_cell_[p];
        int cl = idmrg_cell_l_[p], cd = idmrg_cell_d_[p], cr = idmrg_cell_r_[p];
        auto x_num = ic_apply_site_transfer(A,cl,cd,cr,
                                             idmrg_op_dense(p%n_uc,opname),
                                             ic_rho_after_[p]);
        auto x_den = ic_apply_site_transfer(A,cl,cd,cr,{},ic_rho_after_[p]);
        return ic_close_expectation(ic_l_before_[p%(int)idmrg_cell_.size()],
                                     chis[p]*chis[p],x_num,x_den);
        }

    // Schmidt weights at every bond of the tiled cell, bond k between cell
    // positions k and k+1 (the last one wraps), each sorted in decreasing
    // order and normalized to sum 1: the eigenvalues of conj(l) r, with l
    // the left fixed point before position k+1 and r the right one after
    // position k, the same pair ic_close_expectation contracts, so they
    // are gauge invariant. Port of pyitensor/idmrg.py's cell_bond_weights,
    // see its docstring: on n_uc=1 the cell has two sites, and a
    // translation-invariant state gives the same spectrum on both bonds.
    std::vector<std::vector<double>>
    idmrg_cell_bond_weights() const
        {
        ic_require_cell("idmrg_cell_bond_weights");
        ic_build_cache();
        int n_cell = (int)idmrg_cell_.size();
        std::vector<std::vector<double>> out;
        for (int k=0;k<n_cell;++k)
            {
            auto const& l = ic_l_before_[(k+1)%n_cell];
            auto const& r = ic_rho_after_[k];
            int chi = ic_chis_[k+1];
            std::vector<Cplx> M((size_t)chi*chi,Cplx(0,0));
            for (int a=0;a<chi;++a)
            for (int c=0;c<chi;++c)
                {
                Cplx lac = std::conj(l[(size_t)a*chi+c]);
                for (int b=0;b<chi;++b) M[(size_t)a*chi+b] += lac*r[(size_t)c*chi+b];
                }
            std::vector<Cplx> evals, evecs;
            ic_geev_all(M,chi,evals,evecs);
            std::vector<double> w(chi);
            double tot = 0;
            for (int i=0;i<chi;++i) { w[i] = evals[i].real(); tot += w[i]; }
            for (auto& x : w) x /= tot;
            std::sort(w.begin(),w.end(),std::greater<double>());
            out.push_back(std::move(w));
            }
        return out;
        }

    // <opname_i(site p_i) opname_j(site p_i + r)> of a converged
    // idmrg_ground_state()'s infinite chain, r measured in physical sites
    // (r>=0) -- C++ port of pyitensor/idmrg.py's own two_point_correlator,
    // same r=0 same-site convention (M_j @ M_i, see
    // idmrg_correlator_endpoints) and the same Jordan-Wigner treatment for
    // fermionic operators (the string is threaded across every site
    // strictly between the two endpoints; a pair of odd total fermion
    // parity is rejected, since its string can never close).
    //
    // Positions advance through the *tiled 2-site cell*, while the site
    // type at each position is set by its sublattice (position % n_uc) --
    // the two coincide unless the cell is longer than the unit cell, which
    // is exactly the n_uc=1 case.
    //
    // One deliberate departure from a literal transcription of
    // pyitensor/idmrg.py: that version *composes* the per-site transfer
    // matrices along the string into one (chi^2, chi^2) product and only
    // then applies it to the right fixed point, which costs O(chi^6) per
    // intervening site (a chi^2-by-chi^2 matrix product). Here the same
    // chain is instead applied to the fixed point one site at a time,
    // right to left -- O(chi^3 d) per site. This is a pure re-association of
    // the same matrix chain, not a different formula, so it returns
    // exactly the same number; it just stops the cost of a correlator
    // sweep from being dominated by matrix-matrix products. Measured on a
    // maxm=24 chain: ~4.1s for a single r=3 correlator before, ~0.01s
    // after.
    Cplx
    idmrg_two_point_correlator(std::string const& opname_i, int p_i,
                                std::string const& opname_j, int r) const
        {
        ic_require_cell("idmrg_two_point_correlator");
        if (r<0)
            throw ITError("Chain::idmrg_two_point_correlator: r must be >= 0");
        int n_uc = idmrg_n_uc_;
        if (p_i<0 || p_i>=n_uc)
            throw ITError("Chain::idmrg_two_point_correlator: p_i must be in 0.."+
                           std::to_string(n_uc-1)+" (n_uc-1), got "+std::to_string(p_i));
        int n_cell = (int)idmrg_cell_.size();
        ic_build_cache();
        auto const& chis = ic_chis_;
        auto const& rho_after = ic_rho_after_;

        std::vector<Cplx> mat_i, mat_j;
        bool strung=false;
        idmrg_correlator_endpoints(opname_i,p_i,opname_j,(p_i+r)%n_uc,r==0,
                                    mat_i,mat_j,strung);

        if (r==0)
            {
            auto const& A = idmrg_cell_[p_i];
            auto x_num = ic_apply_site_transfer(A,idmrg_cell_l_[p_i],idmrg_cell_d_[p_i],
                                                 idmrg_cell_r_[p_i],mat_i,rho_after[p_i]);
            auto x_den = ic_apply_site_transfer(A,idmrg_cell_l_[p_i],idmrg_cell_d_[p_i],
                                                 idmrg_cell_r_[p_i],{},rho_after[p_i]);
            return ic_close_expectation(ic_l_before_[p_i%n_cell],
                                         chis[p_i]*chis[p_i],x_num,x_den);
            }

        int k_j = (p_i+r)%n_cell;
        std::vector<Cplx> x_num = rho_after[k_j], x_den = rho_after[k_j];
        for (int step=r; step>=0; --step)
            {
            int k = (p_i+step)%n_cell;
            std::vector<Cplx> M;
            if (step==r)      M = mat_j;
            else if (step==0) M = mat_i;
            // An open Jordan-Wigner string puts F on each intervening
            // site; the denominator (x_den) stays the plain transfer
            // throughout either way -- it is the norm, and carries no
            // operator content at all.
            else if (strung)  M = idmrg_op_dense(k%n_uc,"F");
            auto const& A = idmrg_cell_[k];
            int cl = idmrg_cell_l_[k], cd = idmrg_cell_d_[k], cr = idmrg_cell_r_[k];
            x_num = ic_apply_site_transfer(A,cl,cd,cr,M,x_num);
            x_den = ic_apply_site_transfer(A,cl,cd,cr,{},x_den);
            }
        return ic_close_expectation(ic_l_before_[p_i % n_cell],
                                     chis[p_i]*chis[p_i],x_num,x_den);
        }

    // The "local superblock gap": re-diagonalize the *same* 2-site
    // effective Hamiltonian the growing algorithm already solved for its
    // ground state at the very last micro-step, but for its second-lowest
    // eigenvalue instead, and return the difference -- C++ port of
    // pyitensor/idmrg.py's own local_excitation_gap. See that function's
    // own docstring for the full rationale (in particular why the
    // orthogonality constraint is enforced here as an exact projector
    // P = I - |psi0><psi0| rather than via finite-DMRG's soft
    // overlap-penalty weight) and for its accuracy caveat: this has no
    // momentum label and reuses HL/HR exactly as they converged for the
    // *ground* state, so it is a cheap cross-check, not a variationally
    // optimal excited state.
    //
    // The stored superblock energy carries idmrg_ground_state's own
    // per-site baseline shift, but this returns a *difference* of two
    // eigenvalues of the same shifted operator, so the shift cancels
    // exactly.
    // (gap, e0 as re-solved here, e0 as the growth loop reported it) --
    // see idmrg_local_excitation_gap_detail's own comment below for why
    // the last two are worth handing back separately.
    struct LocalGap { double gap, e0_fresh, e0_stored; };

    double
    idmrg_local_excitation_gap(int niter) const
        { return idmrg_local_excitation_gap_detail(niter).gap; }

    // Same calculation, also returning the ground eigenvalue this method
    // re-solved for and the one idmrg_ground_state's own final micro-step
    // reported. They agree whenever the growth loop actually found its own
    // local effective Hamiltonian's ground state, which is the ordinary
    // case; a large disagreement means it did not -- the growth loop
    // warm-starts every micro-step from the previous one and so stays on
    // whatever branch it started on, while this method also searches from
    // a random start, and with ConserveQNs=false (mpscpp3/get_sites.h)
    // nothing confines that search to the converged state's own particle-
    // number sector. infinitechain.py surfaces the disagreement as a
    // Python warning rather than swallowing it, since in that situation
    // the returned gap is a genuine spectral gap of the stored operator
    // but no longer a gap "above the state whose observables vev/
    // correlator report".
    LocalGap
    idmrg_local_excitation_gap_detail(int niter) const
        {
        if (!have_idmrg_superblock_)
            throw ITError("Chain::idmrg_local_excitation_gap: called before "
                           "idmrg_ground_state (no stored local superblock)");
        Index phys_L = idmrg_sb_phys_L_, phys_R = idmrg_sb_phys_R_;
        Index HL_ket = idmrg_sb_HL_ket_, HR_ket = idmrg_sb_HR_ket_;
        Index HL_bra = idmrg_sb_HL_bra_, HR_bra = idmrg_sb_HR_bra_;
        bool have_HL_ket = idmrg_sb_have_HL_ket_, have_HR_ket = idmrg_sb_have_HR_ket_;
        ITensor const& HL = idmrg_sb_HL_;
        ITensor const& HR = idmrg_sb_HR_;

        size_t dim_in = (size_t)dim(phys_L)*dim(phys_R);
        if (have_HL_ket) dim_in *= (size_t)dim(HL_ket);
        if (have_HR_ket) dim_in *= (size_t)dim(HR_ket);
        if (dim_in < 2)
            throw ITError("Chain::idmrg_local_excitation_gap: the local Hilbert space "
                           "has dimension "+std::to_string(dim_in)+" -- too small to hold "
                           "a state orthogonal to the ground state");

        // Same effective Hamiltonian idmrg_local_solve built, rebuilt here
        // verbatim from the stored pieces.
        auto matvec = [&](ITensor v) -> ITensor
            {
            if (HL) v *= HL;
            v *= idmrg_sb_W_pL_;
            v *= idmrg_sb_W_pR_;
            if (HR) v *= HR;
            v.noPrime();
            if (have_HL_ket) v = replaceInds(v,{HL_bra},{HL_ket});
            if (have_HR_ket) v = replaceInds(v,{HR_bra},{HR_ket});
            return v;
            };

        ITensor psi0 = idmrg_sb_theta_;
        double n0 = norm(psi0);
        if (n0 == 0.0)
            throw ITError("Chain::idmrg_local_excitation_gap: stored local ground "
                           "vector has zero norm");
        psi0 /= n0;

        int kd = std::max(niter,2);
        kd = std::min<int>(kd,(int)std::min<size_t>(dim_in,200));

        // BOTH eigenvalues below come from a fresh solve of this same
        // stored operator, at the same solver strength -- the ground one
        // is NOT taken from idmrg_sb_energy_ (the growth loop's own
        // value), even though that value is by construction the Ritz value
        // of idmrg_sb_theta_ under exactly this operator. The two need not
        // be solved equally hard: the growth loop runs at
        // krylovdim=Infinite_Many_Body_Chain.niter (30 by default) with 2
        // restarts, warm-started from McCulloch's wavefunction prediction,
        // while this method runs at krylovdim=niter (200 by default) with
        // 4 restarts from a random start. Arnoldi's own convergence test
        // bounds the distance to *some* eigenvalue, not to the lowest one,
        // so the growth loop can stop on a low-lying excited eigenvalue
        // that this method's stronger solve would step past -- and mixing
        // the two is then not a difference of two eigenvalues of one
        // operator at all. (This is a separate matter from the shifted
        // deflation below, which is what actually caused the reported
        // negative gaps; solving both here is what makes the returned
        // number a well-defined function of the stored superblock alone,
        // independent of how hard the growth loop happened to solve, and
        // it is what idmrg_local_excitation_gap_detail reports back so
        // infinitechain.py can warn when the two disagree.)
        //
        // The warm start is still tried (it is nearly free -- a Krylov
        // space grown from a near-exact eigenvector hits happy breakdown
        // almost immediately) and kept only if it wins, since it converges
        // to full accuracy in the ordinary case where the growth loop did
        // find the local ground state.
        auto ground_solve = [&](ITensor const& start)
            {
            return arnoldi_smallest_real(matvec,start,kd,4,Sel::SR,Cplx(0,0),1e-10);
            };
        auto best = ground_solve(psi0);
        auto from_random = ground_solve(randomITensorC(psi0.inds()));
        if (from_random.first.real() < best.first.real()) best = from_random;
        double e0 = best.first.real();
        psi0 = best.second;
        psi0 /= norm(psi0);

        // The excited solve looks for the lowest eigenvalue of this same
        // operator restricted to psi0's orthogonal complement. The obvious
        // way to write that -- the bare projector P = I - |psi0><psi0| and
        // the operator P H P -- is WRONG here, and was the actual cause of
        // the large negative gaps this method used to return. P H P is
        // Hermitian and does agree with H on the complement, but it also
        // carries psi0 itself as an eigenvector with eigenvalue exactly
        // ZERO. That extra eigenvalue is harmless only while the rest of
        // the spectrum lies below it; the moment the operator's own ground
        // eigenvalue is POSITIVE, 0 becomes the smallest eigenvalue of
        // P H P and is exactly what a smallest-eigenvalue solver is asked
        // to find. Deflation keeps psi0 out of the Krylov space in exact
        // arithmetic only -- rounding regrows the component every
        // iteration, and a restarted solver targeting the bottom of the
        // spectrum then locks onto it. The returned "gap" is 0 - e0, i.e.
        // exactly minus the stored superblock energy: confirmed on a
        // spinful (c,f) Kondo chain at maxm=16, where this method returned
        // -358.003 meV against a stored energy of +0.358002587681, digit
        // for digit, and reproduced in isolation on a random Hermitian
        // matrix shifted to a positive ground energy (the deflated solve
        // returns 0.0 with |<psi0|v>|^2 = 1, i.e. psi0 itself).
        //
        // Whether the stored superblock energy is positive is not under
        // anyone's control: idmrg_subtract_energy_baseline leaves it as a
        // small residual boundary term of either sign, which is why this
        // struck one model at maxm=16 and not the same model at maxm=8
        // (energy -1.05, negative, correct answer).
        //
        // The fix is to SHIFT rather than merely project: send psi0's own
        // eigenvalue to sigma, far above the bottom of the spectrum, so it
        // can never be the answer, while leaving the complement untouched.
        // A = P H P + sigma |psi0><psi0| is still Hermitian, still agrees
        // with H on the complement, and its smallest eigenvalue now IS the
        // first excited state.
        double sigma = e0 + 10.0*(1.0+std::abs(e0));
        auto deflate = [&](ITensor v) -> ITensor
            { return v - psi0*eltC(dag(psi0)*v); };
        auto deflated = [&](ITensor v) -> ITensor
            {
            Cplx c = eltC(dag(psi0)*v);
            ITensor out = deflate(matvec(v - psi0*c));
            return out + (sigma*c)*psi0;
            };

        // Two independent safety nets on top of the shift, both no-ops in
        // the ordinary case. (1) If the solve still comes back sitting on
        // psi0, sigma was not far enough above the spectrum -- push it up
        // and retry. (2) If it comes back BELOW the ground eigenvalue
        // accepted above, then that ground solve, not this one, was the
        // one that missed: promote the lower state and re-deflate against
        // it. Each promotion strictly lowers e0, so this terminates; the
        // spurious psi0 mode can no longer be promoted, since the shift
        // put its eigenvalue at sigma.
        double e1 = 0.0;
        for (int round=0; round<4; ++round)
            {
            auto result = arnoldi_smallest_real(deflated,
                    deflate(randomITensorC(psi0.inds())),kd,4,Sel::SR,Cplx(0,0),1e-10);
            e1 = result.first.real();
            ITensor v1 = result.second;
            double nv = norm(v1);
            // A zero-norm eigenvector means the solver gave up without
            // producing one; there is nothing to promote or test against,
            // so keep the value it did return rather than deflating
            // against a zero vector on the next round.
            if (nv <= 0.0) break;
            v1 /= nv;
            if (std::norm(eltC(dag(psi0)*v1)) > 0.5)
                { sigma = e0 + 100.0*(sigma-e0); continue; }
            if (e1 >= e0 - 1e-10*(1.0+std::abs(e0))) break;
            e0 = e1;
            psi0 = v1;
            sigma = e0 + 10.0*(1.0+std::abs(e0));
            }
        // e1 and e0 are eigenvalues of the same Hermitian operator, the
        // second one restricted to the first's orthogonal complement, so
        // the difference is non-negative by construction -- but only up to
        // the solver's own precision when the two are the same eigenvalue
        // of a degenerate level. Flatten a rounding-level negative to
        // exactly zero; anything genuinely negative is left visible.
        double gap = e1-e0;
        if (gap<0.0 && gap>-1e-10*(1.0+std::abs(e0))) gap = 0.0;
        return {gap,e0,idmrg_sb_energy_};
        }

    // <opname> at site p of a converged multi-site (n_uc>2) VUMPS state.
    // AC[p] is already the exactly normalized single-site reduced state by
    // construction of the mixed canonical gauge, so this is a plain
    // contraction with no eigenproblem -- same formula the grouped
    // vumps_onsite_expectation uses, with the relevant AC picked out of the
    // cell instead of embedded into a supersite operator.
    Cplx
    vms_onsite_expectation(std::string const& opname, int p) const
        {
        if (!have_vms_snapshot_)
            throw ITError("Chain::vms_onsite_expectation: called before a "
                           "multi-site vumps_ground_state");
        int n_uc = (int)vms_rows_.size();
        if (p<0 || p>=n_uc)
            throw ITError("Chain::vms_onsite_expectation: p out of range");
        int D = vms_D_, d = vms_rows_[p].d;
        auto M = idmrg_op_dense(p,opname);
        auto const& AC = vms_AC_[p];
        auto AC_op = vx_apply_op_ket(M,AC,D,d);
        Cplx num(0,0), den(0,0);
        for (size_t k=0;k<AC.size();++k)
            {
            num += std::conj(AC[k])*AC_op[k];
            den += std::conj(AC[k])*AC[k];
            }
        return num/den;
        }

    // <opname_i(p_i) opname_j(p_i+r)> of a converged multi-site VUMPS
    // state, r in physical sites. Puts the mixed-gauge centre at p_i (so
    // AC[p_i] carries the exact normalization and everything to its left is
    // already the identity), then walks right through AR, which is exactly
    // right-orthonormal so the tail beyond the second operator closes to
    // the identity with no eigenproblem either. Jordan-Wigner strings are
    // threaded exactly as idmrg_two_point_correlator does.
    Cplx
    vms_two_point_correlator(std::string const& opname_i, int p_i,
                              std::string const& opname_j, int r) const
        {
        if (!have_vms_snapshot_)
            throw ITError("Chain::vms_two_point_correlator: called before a "
                           "multi-site vumps_ground_state");
        int n_uc = (int)vms_rows_.size();
        if (p_i<0 || p_i>=n_uc)
            throw ITError("Chain::vms_two_point_correlator: p_i out of range");
        if (r<0)
            throw ITError("Chain::vms_two_point_correlator: r must be >= 0");
        int D = vms_D_;
        bool strung=false;
        std::vector<Cplx> mat_i, mat_j;
        int p_j = (p_i+r) % n_uc;
        idmrg_correlator_endpoints(opname_i,p_i,opname_j,p_j,/*same_site=*/r==0,
                                    mat_i,mat_j,strung);
        if (r==0)
            {
            // idmrg_correlator_endpoints already composed the two matrices
            // into mat_i for the same-site case (its own r=0 convention).
            auto M = mat_i;
            int d = vms_rows_[p_i].d;
            auto const& AC = vms_AC_[p_i];
            auto AC_op = vx_apply_op_ket(M,AC,D,d);
            Cplx num(0,0), den(0,0);
            for (size_t k=0;k<AC.size();++k)
                {
                num += std::conj(AC[k])*AC_op[k];
                den += std::conj(AC[k])*AC[k];
                }
            return num/den;
            }
        auto const& AC = vms_AC_[p_i];
        int d_i = vms_rows_[p_i].d;
        Cplx den(0,0);
        for (size_t k=0;k<AC.size();++k) den += std::conj(AC[k])*AC[k];
        auto X = vms_push_left(vx_eye(D),AC,D,d_i,mat_i,true);
        for (int step=1; step<=r; ++step)
            {
            int pos = (p_i+step) % n_uc;
            int d = vms_rows_[pos].d;
            if (step==r)
                X = vms_push_left(X,vms_AR_[pos],D,d,mat_j,true);
            else if (strung)
                X = vms_push_left(X,vms_AR_[pos],D,d,idmrg_op_dense(pos,"F"),true);
            else
                X = vms_push_left(X,vms_AR_[pos],D,d,{},false);
            }
        Cplx tr(0,0);
        for (int i=0;i<D;++i) tr += X[i*D+i];
        return tr/den;
        }

    // VUMPS ground state (Zauner-Stauber et al., arXiv:1701.07035;
    // Vanderstraeten/Haegeman/Verstraete, arXiv:1810.07006, Algorithm 4)
    // -- C++ port of pyitensor/vumps.py's vumps_ground_state, itself an
    // alternative to idmrg_ground_state's growing/infinite-size algorithm:
    // solves directly, at a FIXED target bond dimension D and in the
    // thermodynamic limit, for the mixed-gauge {AL,AR,C} fixed point of a
    // single (grouped) supersite's transfer/Hamiltonian environment. See
    // pyitensor/vumps.py's own module docstring for the full algorithm
    // derivation (regularized GL/GR environment solves, H_AC/H_C
    // eigenproblems, the orthogonal-Procrustes AL/AR update) and for the
    // documented D>1 convergence-robustness caveats this port shares
    // (single-attempt VUMPS from a random start is not reliable for D>1;
    // mitigated the same way, a D-ramp with multiple restarts per step,
    // including the "beat a known-good smaller-D energy" safety-net
    // budget -- see the ramp's own comment below).
    //
    // Same scope as idmrg_ground_state: n_uc<=2 (this Chain's own
    // site_types), Hermitian only, and -- specific to VUMPS/the
    // excitation ansatz -- every 2-site term must have "reach" (grouped-
    // supersite separation) exactly 1 (checked below, throws ITError
    // otherwise; TFIM/Heisenberg/XX-style nearest-neighbor models satisfy
    // this trivially once grouped into a <=2-site supersite).
    //
    // Unlike idmrg_ground_state (which works entirely with genuine
    // ITensor tensor-network objects), this method and its private
    // helpers (see "-- VUMPS / excitation ansatz private helpers --"
    // below, near idmrg_make_W_end) build a dense (Dw,Dw,d_g,d_g)
    // finite-state automaton array directly from idmrg_classify_terms/
    // idmrg_channels_at/idmrg_build_row's own already-validated dense
    // per-sublattice output (reused verbatim, not re-derived), then group
    // adjacent sublattices' automaton rows into one supersite exactly
    // mirroring pyitensor/vumps.py's own _group_automaton -- see
    // vumps_group_automaton's own comment.
    //
    // On return, this Chain's own private snapshot (vumps_AL_/vumps_AR_/
    // vumps_C_/vumps_GL_/vumps_GR_/vumps_W_) is set so
    // vumps_excitation_energies() can be called afterward on the same
    // Chain instance -- mirrors idmrg_ground_state's own
    // have_idmrg_snapshot_ pattern.
    VumpsResult
    vumps_ground_state(std::vector<MOTerm> const& terms_intra,
                        std::vector<MOTerm> const& terms_inter,
                        int D, double tol, int maxiter, int nrestarts,
                        int niter_lanczos = vx_lanczos_niter_)
        {
        reject_sector("vumps_ground_state"); // dense uniform tensors below
        int n_uc = sites_.length();
        // User-facing, recoverable input validation -- throw ITError (a
        // catchable C++ exception pybind11 turns into a Python exception),
        // NOT the Error(...) macro (which aborts the whole process, no
        // exception to catch -- confirmed directly: an earlier version of
        // this guard used Error(...) here and a plain invalid D=0 call
        // took down the entire Python interpreter instead of raising).
        if (D<1)
            throw ITError("Chain::vumps_ground_state: D must be >= 1");
        if (nrestarts<1)
            throw ITError("Chain::vumps_ground_state: nrestarts must be >= 1");

        std::vector<IdmrgOnsite> onsite;
        std::vector<IdmrgBond> bonds;
        idmrg_classify_terms(terms_intra,terms_inter,n_uc,onsite,bonds);
        std::vector<std::vector<IdmrgChan>> chans(n_uc);
        for (int p=0;p<n_uc;++p) chans[p] = idmrg_channels_at(bonds,n_uc,p);
        std::vector<IdmrgAutomatonRow> rows;
        rows.reserve(n_uc);
        for (int p=0;p<n_uc;++p)
            rows.push_back(idmrg_build_row(p,n_uc,bonds,onsite,
                                            chans[p],chans[(p+1)%n_uc]));
        // the Hamiltonian's own unit, for every stopping test below that is
        // an energy (see vx_hamiltonian_unit)
        double hunit = vx_hamiltonian_unit(onsite,bonds);
        vumps_hunit_ = hunit;

        int Dw=0, d_g=0;
        std::vector<Cplx> W;
        // n_uc > 2 goes to the sequential multi-site algorithm, which never
        // groups the cell and so costs linearly rather than exponentially
        // in n_uc -- see the "Sequential multi-site VUMPS" block above and
        // pyitensor/vumps_ms.py's own module docstring. n_uc <= 2 stays on
        // the grouped path purely so its already-validated values do not
        // move; the two agree to machine precision where both apply.
        //
        // ... and so does a Hamiltonian whose couplings reach further than
        // one unit cell, at ANY n_uc: the grouped path below is specialized
        // to a reach-1 automaton (one accumulated GL, one GR, a list of
        // one-site-away bond channels), which is exactly what grouping buys
        // and exactly what a longer-range coupling takes away, while the
        // sequential solver's channel-resolved environments subsume it. The
        // grouping is done first for n_uc<=2 (cheap there, and needed to
        // read the reach off the automaton) but never for n_uc>2, where
        // d_g would be the exponential object this whole branch avoids.
        // Mirrors vumps.vumps_ground_state's own dispatch on the "python"
        // side; see pyitensor/vumps_ms.py's module docstring for the cost
        // argument, and tests/test_infinite_long_range.py.
        bool use_multisite = (n_uc>2);
        if (!use_multisite)
            {
            vumps_group_automaton(rows,n_uc,Dw,d_g,W);
            use_multisite = !vumps_is_reach_one(W,Dw,d_g);
            }
        if (use_multisite)
            {
            std::mt19937_64 rng_ms(std::random_device{}());
            auto run = vms_ground_state(rows,D,tol,maxiter,niter_lanczos,
                                         nrestarts,rng_ms,hunit);
            vms_AL_ = run.AL; vms_AR_ = run.AR; vms_C_ = run.C; vms_AC_ = run.AC;
            vms_rows_ = rows; vms_D_ = D;
            have_vms_snapshot_ = true;
            have_vumps_snapshot_ = false;   // the grouped consumers cannot read this
            VumpsResult out_ms;
            out_ms.e0 = run.e_cell / n_uc;
            out_ms.converged = run.converged;
            out_ms.niter_done = run.niter;
            out_ms.gauge_mismatch = run.mismatch;
            return out_ms;
            }

        // W/Dw/d_g were already filled by the dispatch above (this point is
        // only reached with n_uc<=2 and a reach-1 automaton).
        auto h1 = vumps_onsite_matrix(W,Dw,d_g);
        auto pending = vumps_pending_channels(W,Dw,d_g);

        std::mt19937_64 rng(std::random_device{}());

        VumpsRunResult best; bool have_best=false;
        double best_e = 0.0; bool have_best_e = false; // lowest cell energy seen on the ramp
        std::vector<Cplx> prev_AL, prev_AR; int prev_D=0; bool have_prev=false;
        // The bond dimensions actually solved at on the way to D: 1,2,4,
        // 8,...,D (doubling, always ending exactly at D) -- pyitensor/
        // vumps.py's own _d_ramp, same sequence. Every step is a full
        // multi-restart VUMPS solve costing ~O(D^3), so ramping one
        // integer at a time makes the driver O(D^4) and the ramp, not the
        // solve at the target D, dominates (~100 complete solves to reach
        // D=30, versus 6 here). What the ramp is for is unchanged: each
        // step warm-starts from the previous one via vumps_grow_init,
        // which embeds the old solution in the new tensors' leading block
        // plus noise and assumes nothing about how big the jump is.
        std::vector<int> d_ramp;
        for (int d_cur=1; d_cur<D; d_cur*=2) d_ramp.push_back(d_cur);
        d_ramp.push_back(D);
        for (int D_cur : d_ramp)
            {
            VumpsRung rung(D_cur,D_cur==D,nrestarts,tol,maxiter,hunit);
            int n_here = rung.nstart;
            VumpsRunResult local_best; bool have_local=false;
            for (int attempt=0; attempt<n_here && !rung.settled(); ++attempt)
                {
                VumpsInit init; bool has_init=false;
                if (attempt==0 && have_prev)
                    {
                    init = vumps_grow_init(D_cur,d_g,prev_D,prev_AL,prev_AR,rng);
                    has_init=true;
                    }
                try
                    {
                    auto r = vumps_single_run(D_cur,d_g,h1,pending,rung.tol,rung.maxiter,
                                               niter_lanczos,has_init?&init:nullptr,rng,
                                               hunit);
                    if (verbose_)
                        println("vumps D=",D_cur," attempt=",attempt,": e0=",
                                r.e_cell/n_uc," converged=",r.converged);
                    rung.done.push_back({r.e_cell,r.converged});
                    if (!have_local || rung.better(r,local_best)) { local_best=r; have_local=true; }
                    }
                catch (ITError const& e)
                    {
                    // A degenerate/near-degenerate transfer-matrix spectrum
                    // (vx_dominant_*_fixed_point's own guard, mirroring
                    // pyitensor's _check_dominant_eigenvalue_nondegenerate)
                    // or a singular regularized environment solve -- both
                    // recoverable by simply retrying with a different
                    // random start, exactly like pyitensor's own
                    // vumps_ground_state driver (its own "one_attempt"
                    // catches RuntimeError the same way).
                    if (verbose_)
                        println("vumps D=",D_cur," attempt=",attempt,": failed (",e.what(),")");
                    }
                }
            // a smaller rung gives only a start: go on without it
            if (!have_local && D_cur!=D) continue;
            if (!have_local)
                throw ITError("Chain::vumps_ground_state: every attempt at D="+
                              std::to_string(D_cur)+" failed (degenerate transfer-matrix "
                              "spectrum, or a singular regularized environment solve) -- "
                              "try increasing nrestarts");

            // The variational safety net pyitensor/vumps.py's driver has
            // and this port did not (its own doc comment recorded the
            // omission as a deliberate simplification): a larger bond
            // dimension can only LOWER a variational energy, so a rung
            // that lands above the best smaller-D energy is stuck in a bad
            // basin, and the answer is more attempts rather than accepting
            // it. The extra budget is spent only when that happens, so a
            // healthy ramp costs nothing. The margin is an energy, so below
            // unit scale it is in the Hamiltonian's unit: an absolute 1e-6
            // could never fire below units of about 1e-6 (2026-09-25b
            // audit, finding 24, by reading); at a unit of 1 or more it is
            // the old 1e-6.
            double margin = 1e-6*std::min(1.0,hunit);
            if (have_best_e && local_best.e_cell > best_e + margin)
                {
                for (int extra=0; extra<2*nrestarts; ++extra)
                    {
                    if (local_best.e_cell <= best_e + margin) break;
                    try
                        {
                        VumpsInit init2;
                        bool has2 = have_prev;
                        if (has2) init2 = vumps_grow_init(D_cur,d_g,prev_D,prev_AL,prev_AR,rng);
                        auto r = vumps_single_run(D_cur,d_g,h1,pending,rung.tol,rung.maxiter,
                                                   niter_lanczos,has2?&init2:nullptr,rng,
                                                   hunit);
                        if (verbose_)
                            println("vumps D=",D_cur," extra=",extra,": e0=",
                                    r.e_cell/n_uc," converged=",r.converged);
                        if (rung.better(r,local_best)) local_best = r;
                        }
                    catch (ITError const& e)
                        {
                        if (verbose_)
                            println("vumps D=",D_cur," extra=",extra,": failed (",e.what(),")");
                        }
                    }
                }

            prev_AL = local_best.AL; prev_AR = local_best.AR; prev_D = D_cur; have_prev = true;
            best = local_best; have_best = true;
            if (!have_best_e || local_best.e_cell < best_e)
                { best_e = local_best.e_cell; have_best_e = true; }
            }
        (void)have_best; // always true here: the last rung, D itself, throws when it fails

        VumpsResult out;
        out.e0 = best.e_cell / n_uc;
        out.converged = best.converged;
        out.niter_done = best.niter;
        out.gauge_mismatch = best.mismatch;

        vumps_D_ = D; vumps_dg_ = d_g; vumps_Dw_ = Dw;
        vumps_AL_ = best.AL; vumps_AR_ = best.AR; vumps_C_ = best.C;
        vumps_GL_ = best.GL; vumps_GR_ = best.GR; vumps_W_ = W;
        have_vumps_snapshot_ = true;
        have_vumps_exc_env_ = false; // stale -- rebuilt lazily by vumps_excitation_energies
        return out;
        }

    // Tangent-space/quasiparticle excitation ansatz (Haegeman et al.;
    // Vanderstraeten/Haegeman/Verstraete, arXiv:1810.07006, Sec.6) on top
    // of a converged vumps_ground_state() -- C++ port of
    // pyitensor/idmrg_excitations.py's excitation_energies, mirroring
    // MPSKit.jl's own channel-resolved GBL(k)/GBR(k) construction and
    // 3-term H_eff(k) exactly as that module's own module docstring
    // documents (its "History" section records the eight independent
    // investigation passes needed to get this right on the Python side
    // first -- this port follows that already-validated algorithm
    // line-for-line, in dense arrays, rather than re-deriving anything).
    //
    // Requires vumps_ground_state() to have been called first on this
    // same Chain. The excitation environment (V_L, the channel-resolved
    // background GL_full/GR_full, the mixed AL/AR transfer fixed points,
    // and H_AC's own Rayleigh quotient lam_AC -- see
    // vumps_build_excitation_environment's own comment) is built once,
    // lazily, on the first call, and cached until the next
    // vumps_ground_state() call -- exactly mirroring
    // pyitensor.infinitechain.Infinite_Many_Body_Chain's own
    // _excitation_env caching.
    //
    // Returns the lowest `n` excitation energies (above the ground state)
    // at momentum `k` (radians per unit cell) -- an ordinary (not
    // generalized) Hermitian eigenproblem of size Dx*D (Dx=D*(d_g-1)).
    //
    // Two solvers, picked by that size against `dense_max` (negative, the
    // default, means vumps_h_eff_dense_max_): assemble H_eff(k) and hand
    // it to itensor::zheev_wrapper for small ones, Lanczos on
    // vumps_h_eff_action directly for large ones, falling back to the
    // dense path whenever the iterative solve does not return `n`
    // eigenvalues at an acceptable residual. Same split, and the same
    // thresholds, as pyitensor idmrg_excitations.excitation_energies.
    // The dense path is not vestigial: Dx*D can legitimately be 1 (a D=1
    // spin-1/2 chain), where a Krylov method has nothing to iterate on.
    std::vector<double>
    vumps_excitation_energies(double k, int n, int dense_max=-1)
        {
        if (!have_vumps_snapshot_)
            throw ITError("Chain::vumps_excitation_energies: called before "
                           "vumps_ground_state (no converged grouped VUMPS snapshot)"
                           ". Note that a unit cell longer than 2 sites, "
                           "or a coupling reaching past one unit cell, runs on the "
                           "SEQUENTIAL multi-site solver (vms_ground_state) instead, "
                           "which this backend has no excitation port for -- use "
                           "itensor_version=\"python\" for those, or rewrite the chain "
                           "on a cell that keeps every coupling within adjacent cells");
        int D = vumps_D_, d_g = vumps_dg_;
        int Dx = D*(d_g-1);
        if (Dx<=0)
            throw ITError("Chain::vumps_excitation_energies: d_g<=1 (trivial "
                           "physical dimension after grouping) -- no nontrivial "
                           "tangent-space excitation exists");
        if (n<1)
            throw ITError("Chain::vumps_excitation_energies: n must be >= 1");
        if (!have_vumps_exc_env_) vumps_build_excitation_environment();

        int nH = Dx*D;
        int cut = (dense_max >= 0) ? dense_max : vumps_h_eff_dense_max_;
        std::vector<double> evals;
        if (nH > cut && n < nH)
            {
            auto action = [&](std::vector<Cplx> const& x)
                { return vumps_h_eff_action(k,x); };
            vx_lanczos_lowest(action,nH,n,vumps_h_eff_lanczos_niter_,
                               vumps_h_eff_residual_tol_,vumps_h_eff_residual_max_,
                               evals,vumps_hunit_);
            }
        if (evals.empty())
            {
            auto Hmat = vumps_build_h_eff_dense(k);
            // Hermitize (H_eff(k) is Hermitian by construction -- this only
            // cleans up numerical noise, same convention idmrg_excitations.py's
            // own excitation_energies uses).
            for (int i=0;i<nH;++i)
            for (int j=0;j<nH;++j)
                {
                Cplx v = (Hmat[i*nH+j] + std::conj(Hmat[j*nH+i]))/2.0;
                Hmat[i*nH+j] = v;
                }
            evals = vx_hermitian_eigvals(Hmat,nH); // ascending
            }
        int take = std::min(n,(int)evals.size());
        std::vector<double> out(take);
        for (int i=0;i<take;++i) out[i] = evals[i] - vumps_lam_AC_;
        return out;
        }

    // The n lowest eigenpairs of H_eff(k) (raw eigenvalues, not yet
    // measured from the ground state), the same solver split and the same
    // fallback as vumps_excitation_energies, but keeping the eigenvectors:
    // each is a (Dx,D) row-major tangent-space parameter X, flat as
    // j*D+r, the shape pyitensor idmrg_excitations.excitation_energies(
    // return_vectors=True) returns. Written beside vumps_excitation_energies
    // rather than under it so that one's results stay byte-identical.
    void
    vumps_excitation_eigenpairs(double k, int n, int dense_max,
                                 std::vector<double>& evals,
                                 std::vector<std::vector<Cplx>>& vecs)
        {
        int D = vumps_D_, d_g = vumps_dg_;
        int Dx = D*(d_g-1);
        int nH = Dx*D;
        int cut = (dense_max >= 0) ? dense_max : vumps_h_eff_dense_max_;
        evals.clear(); vecs.clear();
        if (nH > cut && n < nH)
            {
            auto action = [&](std::vector<Cplx> const& x)
                { return vumps_h_eff_action(k,x); };
            vx_lanczos_lowest(action,nH,n,vumps_h_eff_lanczos_niter_,
                               vumps_h_eff_residual_tol_,vumps_h_eff_residual_max_,
                               evals,vumps_hunit_,&vecs);
            }
        if (evals.empty())
            {
            auto Hmat = vumps_build_h_eff_dense(k);
            auto Hh = vx_hermitize(Hmat,nH);
            std::vector<double> ev; std::vector<Cplx> evec_col;
            vx_hermitian_eig_full(Hh,nH,ev,evec_col); // ascending
            int take = std::min(n,nH);
            evals.assign(ev.begin(),ev.begin()+take);
            vecs.assign(take,std::vector<Cplx>((size_t)nH));
            for (int j=0;j<take;++j)
            for (int i=0;i<nH;++i)
                vecs[j][i] = evec_col[i+(size_t)j*nH];
            }
        }

    // A solver for the transposed, deflated geometric-series map
    //
    //     (I - phase*T + Pi)[G] = source,   T[G] = E applied to G,
    //
    // with Pi[G] = I * sum(X0*G) the dominant eigenvalue's own projector
    // in the BILINEAR pairing sum_a X[a]*Y[a] (no conjugation) -- C++
    // port of pyitensor idmrg_excitations._spectral_resolvent, whose
    // docstring has the reasoning (Pi at every momentum, not only at
    // k=0, so that the conditioning is bounded uniformly in k). LU
    // factored once and reused below vx_resolvent_dense_max_, matrix-free
    // BiCGSTAB above it with the dense solve as the fallback, the same
    // split vx_resolvent_build makes.
    static std::function<std::vector<Cplx>(std::vector<Cplx> const&)>
    vx_spectral_resolvent(int D, Cplx phase, std::vector<Cplx> const& E,
                           std::vector<Cplx> const& X0, bool from_left)
        {
        int n = D*D;
        auto action = [=](std::vector<Cplx> const& x)->std::vector<Cplx>
            {
            auto Tx = from_left ? vx_apply_transfer_from_left(E,D,x)
                                : vx_apply_transfer(E,D,x);
            Cplx s(0,0);
            for (int i=0;i<n;++i) s += X0[i]*x[i];
            std::vector<Cplx> out((size_t)n);
            for (int i=0;i<n;++i) out[i] = x[i] - phase*Tx[i];
            for (int i=0;i<D;++i) out[i*D+i] += s;
            return out;
            };
        if (n <= vx_resolvent_dense_max_)
            {
            auto lu = std::make_shared<std::vector<Cplx>>(vx_build_linear_map(D,action));
            auto piv = std::make_shared<std::vector<int>>();
            vx_lu_factor(*lu,n,*piv);
            return [lu,piv,n](std::vector<Cplx> const& src)
                { return vx_lu_solve(*lu,*piv,n,src); };
            }
        return [action,D,n](std::vector<Cplx> const& src)
            {
            bool ok = false;
            auto sol = vx_bicgstab(action,src,n,1e-12,20*n,ok);
            if (ok) return sol;
            auto Mat = vx_build_linear_map(D,action);
            return vx_solve(Mat,n,src);
            };
        }

    // v: the (Dx,D) matrix representing the functional X -> <Phi_k(V_L X)
    // | O(k) | Psi> as trace(X^dagger v), for the supersite operator M (d_g x
    // d_g, M[i,o] convention) -- C++ port of pyitensor idmrg_excitations.
    // _spectral_source_vector, whose docstring derives it: the j=0 term on
    // AC, a geometric series of (AR,AR) transfers to the right and of
    // (AL,AL) transfers to the left, each resummed by one transposed solve
    // so that the whole vector costs two solves per momentum. The fixed
    // points of the two chains are written in closed form,
    // C^dagger C and C C^dagger, trace-normalized.
    std::vector<Cplx>
    vumps_spectral_source_vector(std::vector<Cplx> const& M, double k) const
        {
        int D = vumps_D_, d_g = vumps_dg_;
        int Dgd = D*d_g, Dx = Dgd-D;
        auto const& AL = vumps_AL_; auto const& AR = vumps_AR_; auto const& C = vumps_C_;
        auto AC = vumps_compose_AL_C(AL,C,D,d_g);

        // rho_R = C^dagger C, rho_L = C C^dagger, each of trace 1.
        auto Cd = vx_dagger(C,D,D);
        auto rho_R = vx_matmul(Cd,D,D,C,D,D);
        auto rho_L = vx_matmul(C,D,D,Cd,D,D);
        Cplx tR(0,0), tL(0,0);
        for (int i=0;i<D;++i) { tR += rho_R[i*D+i]; tL += rho_L[i*D+i]; }
        for (auto& z : rho_R) z /= tR;
        for (auto& z : rho_L) z /= tL;

        auto E_RR = vx_op_transfer_matrix(AR,D,d_g,AR,false,{});
        auto E_LL = vx_op_transfer_matrix(AL,D,d_g,AL,false,{});
        Cplx phase = std::exp(Cplx(0.0,k));
        auto solve_R = vx_spectral_resolvent(D,phase,E_RR,rho_R,false);
        auto solve_L = vx_spectral_resolvent(D,1.0/phase,E_LL,rho_L,true);
        auto I = vx_eye(D);

        // j == 0.
        auto v = vx_apply_op_ket(M,AC,D,d_g);

        // j > 0: the transposed chain starts from apply_transfer(E_RR_O, I).
        auto E_RR_O = vx_op_transfer_matrix(AR,D,d_g,AR,true,M);
        auto G = solve_R(vx_apply_transfer(E_RR_O,D,I));
        auto tr = vx_cap_right(AC,D,d_g,G);
        for (size_t i=0;i<v.size();++i) v[i] += phase*tr[i];

        // j < 0: the mirror, starting from apply_transfer_from_left(E_LL_O, I).
        auto E_LL_O = vx_op_transfer_matrix(AL,D,d_g,AL,true,M);
        G = solve_L(vx_apply_transfer_from_left(E_LL_O,D,I));
        auto tl = vx_cap_left(G,AC,D,d_g);
        for (size_t i=0;i<v.size();++i) v[i] += tl[i]/phase;

        // V_L^dagger @ v.
        std::vector<Cplx> out((size_t)Dx*D,Cplx(0,0));
        for (int j=0;j<Dx;++j)
        for (int r=0;r<D;++r)
            {
            Cplx acc(0,0);
            for (int i=0;i<Dgd;++i) acc += std::conj(vumps_VL_[i*Dx+j])*v[i*D+r];
            out[j*D+r] = acc;
            }
        return out;
        }

    // Result of vumps_spectral_weights: the n lowest excitation energies
    // (above the ground state) at momentum k, the delta-peak weight
    // |<k,a|O(k)|Psi>|^2 of each, and the branch-complete total
    // ||v||^2 = the connected static structure factor at k.
    struct SpectralWeights
        {
        std::vector<double> energies, weights;
        double total = 0.0;
        };

    // C++ port of pyitensor idmrg_excitations.spectral_weights for the
    // operator `opname` on sub-site p of the unit cell. Requires
    // vumps_ground_state first, like vumps_excitation_energies.
    SpectralWeights
    vumps_spectral_weights(std::string const& opname, int p, double k, int n,
                            int dense_max=-1)
        {
        if (!have_vumps_snapshot_)
            throw ITError("Chain::vumps_spectral_weights: called before "
                           "vumps_ground_state (no converged grouped VUMPS snapshot)");
        int n_uc = sites_.length();
        if (p<0 || p>=n_uc)
            throw ITError("Chain::vumps_spectral_weights: p must be in 0.."+
                           std::to_string(n_uc-1)+", got "+std::to_string(p));
        int D = vumps_D_, d_g = vumps_dg_;
        int Dx = D*(d_g-1);
        if (Dx<=0)
            throw ITError("Chain::vumps_spectral_weights: d_g<=1 (trivial "
                           "physical dimension) -- no tangent-space excitation");
        if (n<1)
            throw ITError("Chain::vumps_spectral_weights: n must be >= 1");
        if (!have_vumps_exc_env_) vumps_build_excitation_environment();

        std::vector<double> ev; std::vector<std::vector<Cplx>> vecs;
        vumps_excitation_eigenpairs(k,n,dense_max,ev,vecs);
        auto M = vumps_embed_group_operator({{p, idmrg_op_dense(p,opname)}});
        auto v = vumps_spectral_source_vector(M,k);

        SpectralWeights out;
        for (size_t a=0;a<ev.size();++a)
            {
            Cplx ov(0,0); // vdot(X,v)
            for (size_t i=0;i<v.size();++i) ov += std::conj(vecs[a][i])*v[i];
            out.energies.push_back(ev[a]-vumps_lam_AC_);
            out.weights.push_back(std::norm(ov));
            }
        double tot = 0.0;
        for (auto const& z : v) tot += std::norm(z);
        out.total = tot;
        return out;
        }

    // <opname> at sub-site p (0..n_uc-1) of a converged vumps_ground_state()
    // -- C++ port of pyitensor/vumps.py's onsite_expectation, computed
    // directly from AC (Vanderstraeten, Haegeman, Verstraete,
    // arXiv:1810.07006, Eq.(34)): AC already IS the correctly normalized
    // single-(super)site reduced state by construction of the mixed
    // canonical gauge, so no eigenproblem is needed here at all (unlike
    // idmrg_ground_state's own would-be dominant-right-fixed-point
    // machinery, which this backend does not implement -- see this file's
    // module-level comment at IdmrgResult).
    Cplx
    vumps_onsite_expectation(std::string const& opname, int p)
        {
        // Which snapshot exists is decided by vumps_ground_state's own
        // solver dispatch (a cell longer than 2 sites, or a coupling
        // reaching past one unit cell, runs the SEQUENTIAL solver), so
        // read it here rather than making every caller re-derive that
        // rule and pick a method -- which is what infinitechain.py used
        // to do, on `n_uc > 2` alone, and so sent a reach>1 chain on a
        // short cell to the grouped reader that has no snapshot for it.
        if (!have_vumps_snapshot_ && have_vms_snapshot_)
            return vms_onsite_expectation(opname,p);
        if (!have_vumps_snapshot_)
            throw ITError("Chain::vumps_onsite_expectation: called before "
                           "vumps_ground_state (no VUMPS snapshot of either "
                           "kind on this Chain)");
        int n_uc = sites_.length();
        if (p<0 || p>=n_uc)
            throw ITError("Chain::vumps_onsite_expectation: p must be in 0.."+
                           std::to_string(n_uc-1)+" (n_uc-1), got "+std::to_string(p));
        int D = vumps_D_, d_g = vumps_dg_;
        auto AC = vumps_compose_AL_C(vumps_AL_,vumps_C_,D,d_g);
        auto M = vumps_embed_group_operator({{p, idmrg_op_dense(p,opname)}});
        auto AC_op = vx_apply_op_ket(M,AC,D,d_g);
        Cplx val = vx_dot_conj(AC,AC_op);
        double norm = vx_dot_conj(AC,AC).real();
        return val/norm;
        }

    // Endpoint operator matrices, ordering coefficient, and "is a
    // Jordan-Wigner string open between them" for a two-point correlator
    // <opname_i(p_i) opname_j(p_j)>, p_i <= p_j -- the two-factor case of
    // pyitensor/idmrg.py's _term_site_matrices, and deliberately the same
    // rules idmrg_classify_terms applies to a Hamiltonian's own 2-site
    // terms, so a correlator and a Hamiltonian term written with the same
    // operator names cannot disagree about the convention (which endpoint
    // carries the extra F, and whether the sites in between carry one).
    // Throws for a pair of odd total fermion parity: its string can never
    // close, so the correlator is not a well-defined object here.
    // p_i/p_j are SUBLATTICE indices (0..n_uc-1, what idmrg_op_dense and
    // sites_.si expect); `same_site` says whether the two operators are on
    // one and the same physical site (p_i==p_j AND no whole cells between
    // them), which sublattice indices alone cannot express.
    void
    idmrg_correlator_endpoints(std::string const& opname_i, int p_i,
                                std::string const& opname_j, int p_j,
                                bool same_site,
                                std::vector<Cplx>& mat_i,
                                std::vector<Cplx>& mat_j,
                                bool& strung) const
        {
        bool fi = idmrg_is_fermionic(opname_i), fj = idmrg_is_fermionic(opname_j);
        if (same_site)
            {
            int d = dim(sites_.si(p_i+1));
            mat_i = idmrg_matmul(idmrg_op_dense(p_i,opname_j),
                                  idmrg_op_dense(p_i,opname_i),d);
            bool site_ferm = (fi != fj);   // odd number of fermionic factors
            if (site_ferm)
                throw ITError("Chain: two_point_correlator: the operator pair has "
                               "odd total fermion parity -- its Jordan-Wigner string "
                               "cannot be closed");
            mat_j.clear();
            strung = false;
            return;
            }
        if (fi != fj)
            throw ITError("Chain: two_point_correlator: the operator pair has "
                           "odd total fermion parity -- its Jordan-Wigner string "
                           "cannot be closed");
        int di = dim(sites_.si(p_i+1));
        mat_i = idmrg_op_dense(p_i,opname_i);
        mat_j = idmrg_op_dense(p_j,opname_j);
        if (fi) // carry enters false, so a fermionic first endpoint picks up F
            mat_i = idmrg_matmul(idmrg_op_dense(p_i,"F"),mat_i,di);
        // the second endpoint's own parity matches the carry, so it gets none
        strung = fi;
        }

    // <opname_i(site p_i) opname_j(site p_i + r)> of a converged
    // vumps_ground_state()'s infinite chain, r measured in physical sites
    // (r>=0) -- C++ port of pyitensor/vumps.py's two_point_correlator; same
    // r=0 same-site convention (Mj@Mi, via idmrg_matmul) and n_uc-
    // periodicity, built from the mixed-gauge {AC,AR} exactly as that
    // function's own docstring derives (AC placed at the unit cell
    // containing p_i, AR -- exactly right-orthonormal by construction --
    // at every cell strictly to its right, so the right closure needs no
    // eigenproblem, only a direct trace after zero or more plain-AR
    // transfer-tensor applications).
    Cplx
    vumps_two_point_correlator(std::string const& opname_i, int p_i,
                                std::string const& opname_j, int r)
        {
        // See vumps_onsite_expectation for why the snapshot decides the
        // reader here rather than the caller.
        if (!have_vumps_snapshot_ && have_vms_snapshot_)
            return vms_two_point_correlator(opname_i,p_i,opname_j,r);
        if (!have_vumps_snapshot_)
            throw ITError("Chain::vumps_two_point_correlator: called before "
                           "vumps_ground_state (no VUMPS snapshot of either "
                           "kind on this Chain)");
        if (r<0)
            throw ITError("Chain::vumps_two_point_correlator: r must be >= 0");
        int n_uc = sites_.length();
        if (p_i<0 || p_i>=n_uc)
            throw ITError("Chain::vumps_two_point_correlator: p_i must be in 0.."+
                           std::to_string(n_uc-1)+" (n_uc-1), got "+std::to_string(p_i));
        int D = vumps_D_, d_g = vumps_dg_;
        auto AC = vumps_compose_AL_C(vumps_AL_,vumps_C_,D,d_g);
        double norm = vx_dot_conj(AC,AC).real();

        int cell_offset = (p_i + r)/n_uc;
        int p_j = (p_i + r)%n_uc;

        std::vector<Cplx> mat_i, mat_j;
        bool strung = false;
        idmrg_correlator_endpoints(opname_i,p_i,opname_j,p_j,
                                    (cell_offset==0 && p_j==p_i),
                                    mat_i,mat_j,strung);
        // {p: F} for lo <= p < hi -- the piece of the string inside one cell
        auto string_ops = [&](int lo, int hi)
            {
            std::map<int,std::vector<Cplx>> out;
            if (strung)
                for (int p=lo;p<hi;++p) out[p] = idmrg_op_dense(p,"F");
            return out;
            };

        if (cell_offset==0)
            {
            std::vector<Cplx> M;
            if (p_j==p_i)
                {
                M = vumps_embed_group_operator({{p_i, mat_i}});
                }
            else
                {
                auto ops = string_ops(p_i+1,p_j);   // string strictly between
                ops[p_i] = mat_i;
                ops[p_j] = mat_j;
                M = vumps_embed_group_operator(ops);
                }
            auto AC_op = vx_apply_op_ket(M,AC,D,d_g);
            return vx_dot_conj(AC,AC_op)/norm;
            }

        // The string, when open, runs from just right of p_i to the end of
        // the AC cell, across every fully-crossed cell, and from the start
        // of the final cell up to just left of p_j.
        auto ops_i = string_ops(p_i+1,n_uc);
        ops_i[p_i] = mat_i;
        auto Mi_embed = vumps_embed_group_operator(ops_i);
        auto AC_op = vx_apply_op_ket(Mi_embed,AC,D,d_g);
        // Open right-bond object: bra/ket both AC, operator on the ket side
        // only -- this already IS the full left closure (AC's own left leg
        // is summed away here), leaving just the (ket-bond, bra-bond) legs
        // open.
        auto X = vx_left_close(AC_op,AC,D,d_g);
        for (auto& x : X) x /= norm;

        if (cell_offset>1)
            {
            // A fully-crossed cell carries F on ALL of its sub-sites when
            // the string is open, and the plain transfer otherwise.
            std::vector<Cplx> M_cross;
            if (strung) M_cross = vumps_embed_group_operator(string_ops(0,n_uc));
            for (int i=0;i<cell_offset-1;++i)
                X = vms_push_left(X,vumps_AR_,D,d_g,M_cross,strung);
            }

        auto ops_j = string_ops(0,p_j);              // string up to p_j
        ops_j[p_j] = mat_j;
        auto Mj_embed = vumps_embed_group_operator(ops_j);
        X = vms_push_left(X,vumps_AR_,D,d_g,Mj_embed,true);

        Cplx tr(0,0);
        for (int i=0;i<D;++i) tr += X[i*D+i];
        return tr;
        }

    // Apply a periodic (bounded) MPO to `this` Chain's own converged VUMPS
    // snapshot (vumps_AL_ etc, set by a prior vumps_ground_state() or
    // vumps_load_uniform_state() call), returning a NEW mixed-gauge
    // uniform iMPS -- C++ port of pyitensor/vumps.py's own apply_mpo (see
    // this file's own "-- apply_mpo / imps_sum private helpers --" section
    // for the algorithm: vx_grow_by_mpo_n1, then vx_canonicalize_n1, then
    // vumps_complete_mixed_gauge). `this` Chain's own snapshot is left
    // untouched (matches Python's own pure-function semantics) -- call
    // vumps_load_uniform_state() on the result (on this Chain or any other
    // sharing the same site_types) to make vumps_onsite_expectation/
    // vumps_two_point_correlator/a further apply_mpo/imps_sum call see it.
    //
    // W_bulk_flat[p] (p=0..n_uc-1): a dense, row-major (Left,in,out,Right)
    // rank-4 operator tensor at unit-cell sublattice p, size
    // Dw_left[p]*d_p*d_p*Dw_right[p] where d_p=site_dim(p+1) -- the SAME
    // convention pyitensor/vumps.py's own apply_mpo takes (a list of n_uc
    // rank-4 ITensors), just as plain flat arrays instead of ITensor
    // objects. W_bulk_flat must represent a genuinely BOUNDED (non-
    // extensive) periodic operator -- the Hamiltonian's own accumulator
    // automaton is explicitly out of scope, see pyitensor/idmrg.py's own
    // "Applying a (bounded) MPO to the converged iMPS" section docstring
    // for the specific failure mode of feeding it in anyway. maxdim<=0
    // means "no cap" (Python's maxdim=None).
    VumpsUniformResult
    vumps_apply_mpo(std::vector<std::vector<Cplx>> const& W_bulk_flat,
                     std::vector<int> const& Dw_left, std::vector<int> const& Dw_right,
                     double cutoff, int maxdim)
        {
        if (!have_vumps_snapshot_)
            throw ITError("Chain::vumps_apply_mpo: called before vumps_ground_state/"
                           "vumps_load_uniform_state (no converged VUMPS snapshot)");
        int n_uc = sites_.length();
        if ((int)W_bulk_flat.size()!=n_uc || (int)Dw_left.size()!=n_uc || (int)Dw_right.size()!=n_uc)
            throw ITError("Chain::vumps_apply_mpo: expected "+std::to_string(n_uc)+
                           " unit-cell sites in W_bulk_flat/Dw_left/Dw_right");
        std::vector<IdmrgAutomatonRow> rows(n_uc);
        for (int p=0;p<n_uc;++p)
            {
            int d = dim(sites_.si(p+1));
            int left_n=Dw_left[p], right_n=Dw_right[p];
            if ((size_t)left_n*d*d*right_n != W_bulk_flat[p].size())
                throw ITError("Chain::vumps_apply_mpo: W_bulk_flat["+std::to_string(p)+
                               "] size does not match Dw_left*d*d*Dw_right");
            std::vector<Cplx> flat((size_t)left_n*right_n*d*d,Cplx(0,0));
            for (int l=0;l<left_n;++l)
            for (int si=0;si<d;++si)
            for (int so=0;so<d;++so)
            for (int r=0;r<right_n;++r)
                flat[((size_t)l*right_n+r)*d*d+si*d+so] =
                    W_bulk_flat[p][((size_t)l*d+si)*d*right_n + (size_t)so*right_n + r];
            rows[p] = IdmrgAutomatonRow{p,d,left_n,right_n,std::move(flat)};
            }
        int Dw, d_g; std::vector<Cplx> W;
        vumps_group_automaton(rows,n_uc,Dw,d_g,W);
        if (d_g != vumps_dg_)
            throw ITError("Chain::vumps_apply_mpo: W_bulk's own grouped physical "
                           "dimension ("+std::to_string(d_g)+") does not match this "
                           "Chain's own vumps snapshot d_g ("+std::to_string(vumps_dg_)+")");

        int D = vumps_D_;
        auto B = vx_grow_by_mpo_n1(W,Dw,d_g,vumps_AL_,D);
        auto canon = vx_canonicalize_n1(B,Dw*D,d_g,cutoff,maxdim);
        auto mg = vumps_complete_mixed_gauge(canon.AL,canon.D,d_g);

        VumpsUniformResult out;
        out.D = canon.D; out.d_g = d_g; out.AL = canon.AL;
        out.AR = mg.AR; out.C = mg.C; out.AC = mg.AC; out.eta = canon.eta;
        return out;
        }

    // Direct sum of `this` Chain's own converged VUMPS snapshot (state
    // "a") with a second, externally-supplied converged state "b" (AL_b,
    // bond dimension D_b, sharing this Chain's own d_g/n_uc -- state "b"
    // need not have come from a vumps_ground_state() run on this SAME
    // Chain instance; the main intended use is two independently-converged
    // Chains, e.g. two symmetry-related ground states) -- C++ port of
    // pyitensor/vumps.py's own imps_sum. Reliably throws ITError for two
    // *ordinary* VUMPSResults (both individually normalized to eta=1 on
    // both the left AND right transfer eigenvalues by mixed-gauge
    // construction, hence a genuinely degenerate combined dominant
    // eigenvalue -- caught by vx_canonicalize_n1's own vx_dominant_*_
    // fixed_point calls) -- see pyitensor/vumps.py's own "Summing two
    // converged VUMPS iMPS" section docstring for the physical derivation;
    // only two states with a genuine per-site norm mismatch (e.g. one
    // deliberately rescaled) have a well-posed sum. `this` Chain's own
    // snapshot is left untouched.
    VumpsUniformResult
    vumps_imps_sum(int D_b, std::vector<Cplx> const& AL_b, double cutoff, int maxdim)
        {
        if (!have_vumps_snapshot_)
            throw ITError("Chain::vumps_imps_sum: called before vumps_ground_state/"
                           "vumps_load_uniform_state (no converged VUMPS snapshot)");
        int d_g = vumps_dg_;
        if ((size_t)D_b*d_g*D_b != AL_b.size())
            throw ITError("Chain::vumps_imps_sum: AL_b's size does not match D_b*d_g*D_b "
                           "(this Chain's own vumps snapshot d_g="+std::to_string(d_g)+")");
        int Da = vumps_D_, D = Da+D_b;
        std::vector<Cplx> raw((size_t)D*d_g*D,Cplx(0,0));
        for (int p=0;p<d_g;++p)
            {
            for (int i=0;i<Da;++i) for (int j=0;j<Da;++j)
                raw[(size_t)(i*d_g+p)*D+j] = vumps_AL_[(i*d_g+p)*Da+j];
            for (int i=0;i<D_b;++i) for (int j=0;j<D_b;++j)
                raw[(size_t)((Da+i)*d_g+p)*D+(Da+j)] = AL_b[(i*d_g+p)*D_b+j];
            }
        auto canon = vx_canonicalize_n1(raw,D,d_g,cutoff,maxdim);
        auto mg = vumps_complete_mixed_gauge(canon.AL,canon.D,d_g);

        VumpsUniformResult out;
        out.D = canon.D; out.d_g = d_g; out.AL = canon.AL;
        out.AR = mg.AR; out.C = mg.C; out.AC = mg.AC; out.eta = canon.eta;
        return out;
        }

    // Loads an externally-computed mixed-gauge uniform iMPS (e.g. the
    // return value of vumps_apply_mpo/vumps_imps_sum, from this OR another
    // Chain sharing the same site_types) into `this` Chain's own VUMPS
    // snapshot, so vumps_onsite_expectation/vumps_two_point_correlator
    // (and further vumps_apply_mpo/vumps_imps_sum calls) see it -- C++
    // analogue of pyitensor/vumps.py's own duck typing (VUMPSResult and
    // UniformMPS are interchangeable there since onsite_expectation/
    // two_point_correlator only ever read .sites_uc/.n_uc/.AC/.AR).
    // GL/GR/W/e0/converged/niter_done/gauge_mismatch are NOT restored (no
    // meaning for a summed/MPO-applied state, matching pyitensor's own
    // UniformMPS, which drops them too) -- vumps_excitation_energies is
    // therefore not meaningful after this call without a fresh
    // vumps_ground_state().
    void
    vumps_load_uniform_state(int D, int d_g, std::vector<Cplx> const& AL,
                              std::vector<Cplx> const& AR, std::vector<Cplx> const& C)
        {
        if ((size_t)D*d_g*D != AL.size() || (size_t)D*d_g*D != AR.size() || (size_t)D*D != C.size())
            throw ITError("Chain::vumps_load_uniform_state: AL/AR/C sizes inconsistent with D,d_g");
        vumps_D_ = D; vumps_dg_ = d_g;
        vumps_AL_ = AL; vumps_AR_ = AR; vumps_C_ = C;
        have_vumps_snapshot_ = true;
        have_vumps_exc_env_ = false;
        }

    // Read back `this` Chain's own current VUMPS snapshot AL/AR/C -- e.g.
    // to rescale/feed a state into vumps_imps_sum's own AL_b argument on a
    // DIFFERENT Chain, or to inspect a vumps_load_uniform_state()-loaded
    // state -- requires vumps_ground_state/vumps_load_uniform_state to
    // have been called first on this same Chain.
    // The per-site tensors of the sequential multi-site solver, for the
    // Python layer, which groups the cell (pyitensor/vumps.py,
    // grouped_state): which = 'L', 'R' or 'C'.
    std::vector<int>
    vms_dims() const
        {
        if (!have_vms_snapshot_)
            throw ITError("Chain::vms_get_snapshot: called before a "
                           "multi-site vumps_ground_state");
        std::vector<int> out;
        for (auto const& r : vms_rows_) out.push_back(r.d);
        return out;
        }
    int
    vms_bond() const { return vms_D_; }
    std::vector<Cplx> const&
    vms_tensor(char which, size_t p) const
        {
        return (which=='L' ? vms_AL_ : which=='R' ? vms_AR_ : vms_C_).at(p);
        }

    void
    vumps_get_snapshot(int& D, int& d_g, std::vector<Cplx>& AL,
                        std::vector<Cplx>& AR, std::vector<Cplx>& C) const
        {
        if (!have_vumps_snapshot_)
            throw ITError("Chain::vumps_get_snapshot: called before vumps_ground_state/"
                           "vumps_load_uniform_state (no converged VUMPS snapshot)");
        D = vumps_D_; d_g = vumps_dg_; AL = vumps_AL_; AR = vumps_AR_; C = vumps_C_;
        }

    // Real-time IBC-window dynamical correlator S(x,t) =
    // <psi0|A_x exp(-iHt)B_0|psi0> of the infinite chain (Milsted/
    // Vanderstraeten, arXiv:1804.09163, Sec. V.1) -- native ITensor v3
    // counterpart of pyitensor/idmrg_window.py's own
    // dynamical_correlator_td (see that module's own extensive docstring
    // for the algorithm and derivation this follows). Requires
    // idmrg_ground_state() to have been called first on this same Chain
    // (have_idmrg_snapshot_ set there).
    //
    // Unlike pyitensor's own window TDVP (which had to hand-roll every
    // window-aware environment/effective-Hamiltonian function, since
    // pyitensor's generic tdvp.py infers a site's Link via a same-Index
    // chain-neighbor lookup that cannot see a window's extra boundary
    // legs -- see idmrg_window.py's own module docstring), the *real*,
    // vendored ITensor v3 TDVP library (TDVP/tdvp.h) already ships an
    // overload taking explicit left/right boundary tensors
    // (tdvp(psi,H,t,LH,RH,sweeps,args), backed by
    // LocalMPO(H,LH,RH,args)) -- so this port only needs to (1) build an
    // ordinary, explicit finite window MPS/MPO by tiling the converged
    // idmrg_U_/idmrg_rows_ n_window times, and (2) hand idmrg_HL_/idmrg_HR_
    // to that existing overload directly, with no bespoke sweep/
    // environment machinery of its own.
    //
    // idmrg_HL_/idmrg_HR_'s own "bra" leg (idmrg_HL_bra_/idmrg_HR_bra_) is
    // minted via sim() in idmrg_extend_HL/HR (an independent, freshly-named
    // Index, unrelated by construction to idmrg_HL_ket_/idmrg_HR_ket_) --
    // but ITensor's own environment-propagation convention, used
    // everywhere else in this codebase (LocalMPO::makeL/makeR, both here
    // and in the vendored library: `dag(prime(psi(i)))`), instead expects
    // a boundary tensor's own bra leg to be *literally* `prime()` of its
    // own ket leg. relabel_bra_to_prime_ket below performs that one-time
    // conversion (a pure Index relabeling, `replaceInds`) so idmrg_HL_/
    // idmrg_HR_ can be handed to the ordinary tdvp()/LocalMPO machinery
    // unchanged -- confirmed necessary and sufficient by hand-derivation of
    // LocalMPO::makeL's own contraction (see this method's own commit
    // history for the derivation): LH is only ever used *directly* (no
    // propagation needed) at the window's own two open ends, so this
    // relabeling is the only adaptation needed, not a deeper redesign.
    //
    // Every precondition/recoverable-failure check in this method and its
    // private helpers below (idmrg_build_window, idmrg_close_array_chain,
    // ...) uses `throw ITError(...)`, never the `Error(...)` macro --
    // Error() calls itensor::error() (itensor/util/error.h), which prints
    // and unconditionally abort()s the whole process without ever
    // actually throwing, so pybind11 never gets a chance to translate it
    // into a catchable Python exception (see check_kpm_moment's own
    // extensive comment above for the fuller derivation and the
    // Python-side symptom this avoids: a hard interpreter-killing SIGABRT
    // instead of a catchable RuntimeError). Every failure mode here (no
    // prior idmrg_ground_state call, x_values reaching outside the
    // window, a bond-dimension mismatch from poor iDMRG convergence) is
    // exactly this kind of recoverable, caller-facing condition.
    TdWindowResult
    td_dynamical_correlator_window(int n_window, std::string const& opname_A,
                                    std::string const& opname_B,
                                    double dt, int nt,
                                    std::vector<int> const& x_values,
                                    int maxdim, double cutoff, int niter,
                                    bool connected, int p_i)
        {
        if (!have_idmrg_snapshot_)
            throw ITError("Chain::td_dynamical_correlator_window called before "
                  "idmrg_ground_state (no converged environment snapshot "
                  "to cap a window with)");
        if (idmrg_is_fermionic(opname_A)!=idmrg_is_fermionic(opname_B))
            throw std::invalid_argument(
                  "Chain::td_dynamical_correlator_window: the operator pair ("
                  +opname_A+", "+opname_B+") has odd total fermion parity -- "
                  "its Jordan-Wigner string can never close, so <A_x(t) B_0> "
                  "is not a well-defined object on an infinite chain");
        int n_uc = idmrg_n_uc_;
        if (!(0<=p_i && p_i<n_uc))
            throw ITError("Chain::td_dynamical_correlator_window: p_i out of range");
        if (n_window<1)
            throw ITError("Chain::td_dynamical_correlator_window: n_window must be >= 1");

        auto win = idmrg_build_window(n_window);
        int n = win.n;
        // win.n_window_uc, not the requested n_window: the tiling unit is
        // the 2-site cell, so the realized window can be one unit cell
        // longer than asked for (see IdmrgWindow::n_window_uc).
        int center = idmrg_window_center(win.n_window_uc,n_uc,p_i);

        // ITensor's own environment-propagation convention (see this
        // method's own top comment) -- convert once, outside the time
        // loop. Computed *before* perturbing win.psi below, since eshift
        // (just underneath) needs it evaluated on the unperturbed ground
        // window too.
        ITensor LH = idmrg_relabel_bra_to_prime_ket(idmrg_HL_,idmrg_HL_bra_,idmrg_HL_ket_);
        ITensor RH = idmrg_relabel_bra_to_prime_ket(idmrg_HR_,idmrg_HR_bra_,idmrg_HR_ket_);
        // The window perturbed by a fermionic B evolves with the left
        // environment conjugated by the parity of the left block, the part
        // of B's Jordan-Wigner string left of the window (see
        // idmrg_window_parity_env). The vacuum branch keeps LH.
        ITensor LH_B = idmrg_is_fermionic(opname_B) ? idmrg_window_parity_env(LH) : LH;

        // NO eshift/global-phase correction here, unlike the pre-2026-08-29
        // version of this method and unlike an ordinary finite-chain
        // quench. The window's own effective H is built from idmrg_HL_/
        // idmrg_HR_, which are NOT energy-baseline-subtracted, so evolving
        // under it multiplies the state by a large, run-dependent
        // exp(-i*E_win*t). This used to be undone by measuring E_win once
        // (a null tdvp() step on a throwaway copy, whose Rayleigh quotient
        // traces the window's two dangling boundary legs) and applying
        // exp(+i*E_win*t) to every snapshot. That was only ever consistent
        // while the snapshot itself closed those same legs by a bare
        // trace; it does not survive closing them with the cell's own
        // transfer-matrix fixed points (idmrg_close_array_chain), which is
        // what the gauge fix requires -- the two closings genuinely see
        // different energies, exactly as pyitensor/idmrg_window.py's own
        // window_total_energy docstring (point 3) records. Measured after
        // the gauge fix but before this one: v3 tracked the python backend
        // to 2e-6 at t=0 and then drifted linearly, 5.2e-2 by t=0.15.
        //
        // The vacuum branch below removes the factor exactly instead of
        // estimating it: an unperturbed copy of the same window, evolved
        // with the identical eshift-free tdvp() calls and measured every
        // step through the *identical* contraction with the identity
        // operator, carries the same exp(-i*E_win*t); dividing cancels it
        // whatever E_win is and whichever closure is used. Direct port of
        // idmrg_window.py's own dynamical_correlator_td vacuum
        // normalization, including its shallow-copy trick: the two
        // branches need independent tensor lists but must keep the same
        // Index identities the environments LH/RH are keyed on, which an
        // MPS copy gives (every operation below returns a new ITensor
        // rather than mutating one).

        // Sec. V.1 step 3: perturb (B_0|psi>), in place -- keeping an
        // unperturbed copy first, for the vacuum branch (see above).
        IdmrgWindow win_ground = win;
        idmrg_window_apply_local_op(win,center,opname_B);
        // Establish a genuine orthogonality center now (via ITensor's own
        // robust QR-sweep-based position(), which -- unlike inner()/
        // innerC() below -- correctly handles win.psi's own two extra
        // dangling boundary legs at sites 1/n): TDVPWorker (TDVP/tdvp.h)
        // would otherwise do this on its own first call, but the
        // norm-save/restore fix just below needs it established *before*
        // that first call too (norm(MPS) requires isOrtho()).
        win.psi.position(1);
        IdmrgWindow win_vac = win_ground; // unperturbed, evolved alongside
        win_vac.psi.position(1);

        // The disconnected background <A><B>, from the same
        // gauge-consistent unit cell every other static observable on this
        // backend tiles -- this used to tile the raw per-micro-step
        // idmrg_U_ chain instead, i.e. it carried exactly the gauge error
        // idmrg_theta_cell exists to remove (see idmrg_onsite_expectation).
        // One deliberate divergence from pyitensor/idmrg_window.py here:
        // that side's _correlator_cell silently falls back to tiling
        // U_list when no cell was extracted, whereas
        // idmrg_onsite_expectation throws (ic_require_cell). Only a run so
        // short that no macro-iteration ever produced a cell seed can
        // reach it, and a clear error beats a silently gauge-wrong number.
        Cplx mean_B = Cplx(0,0);
        std::map<int,Cplx> background;
        if (connected)
            {
            if (idmrg_is_fermionic(opname_B))
                {
                // A parity-odd operator has <O> = 0 identically (its own
                // Jordan-Wigner string cannot close on a single site), so
                // the disconnected background is zero by symmetry rather
                // than by measurement -- and idmrg_onsite_expectation would
                // return a stringless artifact for it. Mirrors
                // idmrg_window.py's own dynamical_correlator_td.
                for (int x : x_values) background[x] = Cplx(0,0);
                }
            else
                {
                // positions of the tiled cell, two of them at n_uc=1 too
                ic_require_cell("td_dynamical_correlator_window");
                int n_cell = (int)idmrg_cell_.size();
                int p_B = (center-1)%n_cell;
                mean_B = idmrg_onsite_expectation(opname_B,p_B);
                for (int x : x_values)
                    {
                    int p_A = ((center+x-1)%n_cell+n_cell)%n_cell;
                    background[x] = mean_B*idmrg_onsite_expectation(opname_A,p_A);
                    }
                }
            }

        auto sweeps = Sweeps(1);
        sweeps.maxdim() = maxdim;
        sweeps.cutoff() = cutoff;
        sweeps.niter() = niter;
        Args args("Quiet",!verbose_,"Silent",!verbose_,"NumCenter",2,
                   "Truncate",true,"DoNormalize",true);
        Cplx t = Cplx(0.0,-1.0)*Cplx(dt,0.0);

        TdWindowResult out;
        out.xs = x_values;
        out.ts.resize(nt);
        out.S.assign((size_t)nt*x_values.size(),Cplx(0,0));
        for (int it=0; it<nt; ++it)
            {
            out.ts[it] = it*dt;
            auto snap = idmrg_window_snapshot_correlator(win,opname_A,x_values,center);
            // <psi|psi(t)> through the identical contraction (same
            // closure, same calibration) -- divides out the spurious
            // exp(-i*E_win*t) both branches carry, see the block above.
            // Applied to the *raw* snapshot value, before background
            // subtraction, since `background` is computed from the static,
            // un-evolved ground state and never carries that factor.
            Cplx vac = idmrg_window_snapshot_correlator(
                            win_vac,"Id",std::vector<int>{0},center)[0];
            if (std::abs(vac) < 1e-300)
                throw std::runtime_error("Chain::td_dynamical_correlator_window: "
                      "the vacuum amplitude <psi|psi(t)> vanished -- the "
                      "window's own evolution has lost its norm entirely");
            for (size_t ix=0; ix<x_values.size(); ++ix)
                {
                Cplx val = snap[ix]/vac;
                if (connected) val -= background[x_values[ix]];
                out.S[(size_t)it*x_values.size()+ix] = val;
                }
            if (it<nt-1)
                {
                // win.psi is generally not unit-norm (a perturbed,
                // IBC-capped window has no reason to be) -- but
                // ITensorTDVP's own tdvp() always force-renormalizes its
                // input to 1 ("DoNormalize",true, no way to turn off
                // without also disabling the -- needed -- per-bond SVD
                // truncation, see TDVP/tdvp.h's own TDVPWorker). Save/
                // restore the true norm around the call, exactly the fix
                // already established elsewhere in this file for the same
                // issue (quench_tdvp/quench_tdvp_gse/metts_vev's own v(t),
                // see metts_vev's own comment for the full derivation) --
                // but using norm(win.psi) here, *not* those callers' own
                // sqrt(innerC(psi,psi)): innerC()/inner() assume an
                // ordinary open MPS with no dangling legs at sites 1/n,
                // silently mis-contracting (confirmed directly: aborts
                // inside ITensor's own findIndex, "more than one Index
                // found") given win.psi's own two extra boundary legs
                // (idmrg_HL_ket_/idmrg_HR_ket_). norm(MPS), by contrast,
                // just takes the Frobenius norm of the current
                // orthogonality-center tensor (isOrtho() required --
                // hence win.psi.position(1) above, and why this stays
                // correct after every subsequent tdvp() call too, which
                // always leaves win.psi orthogonal, see TDVPWorker's own
                // tail) -- correct regardless of any extra dangling legs,
                // since it never needs to contract them away at all.
                Cplx norm0 = Cplx(norm(win.psi),0.0);
                tdvp(win.psi,win.mpo,t,LH_B,RH,sweeps,args);
                win.psi.normalize();
                win.psi *= norm0;
                // The vacuum branch, stepped identically -- same dt, same
                // sweeps/truncation, same norm save/restore -- so that
                // whatever global factor and whatever truncation drift the
                // perturbed branch picks up, this one picks up too.
                Cplx norm0_vac = Cplx(norm(win_vac.psi),0.0);
                tdvp(win_vac.psi,win_vac.mpo,t,LH,RH,sweeps,args);
                win_vac.psi.normalize();
                win_vac.psi *= norm0_vac;
                }
            }
        return out;
        }

    private:

    // -- conserved sector (QN mode) ------------------------------------
    //
    // Everything below is inert while sector mode is off (has_sector_ ==
    // false): the checks return immediately and mpo_from_terms()/
    // default_mps() take exactly the paths they always did.

    // dense_sites_'s physical indices in site order: the target
    // replaceSiteInds() rebases a de-QN'd MPS onto in to_dense_mps().
    IndexSet
    dense_site_inds() const
        {
        std::vector<Index> v;
        v.reserve(site_types_.size());
        for (size_t k=0;k<site_types_.size();++k) v.push_back(dense_sites_(int(k+1)));
        return IndexSet(std::move(v));
        }

    // Block-sparse (QN) MPS -> the identical wavefunction stored densely on
    // dense_sites_. See promote_to_dense() for why this is exact.
    //
    // The one assumption is that the QN-carrying and dense site indices
    // enumerate their local basis states in the same order, so that basis
    // state k means the same thing on both. That holds because both come
    // from the same ITensor site header with only ConserveQNs flipped
    // (spinhalf.h declares Up then Dn either way, electron.h Emp/Up/Dn/UpDn,
    // ...), and op_charge() right below already depends on exactly this
    // correspondence -- it labels dense_sites_'s matrix elements with
    // sites_'s quantum numbers.
    MPS
    to_dense_mps(MPS const& wf) const
        {
        return replaceSiteInds(removeQNs(wf),dense_site_inds());
        }

    // Drop every piece of session state that was built against the old
    // sites_ -- which, after a SiteSet swap, is all of it.
    void
    forget_everything_built_on_sites()
        {
        have_H_ = false;
        hscale_up_ = 1.0;
        have_wf0_ = false;
        have_wf0_energy_ = false;
        have_bandwidth_min_ = false;
        have_bandwidth_max_ = false;
        have_idmrg_snapshot_ = false;
        have_idmrg_cell_ = false;
        ic_cache_valid_ = false;
        have_idmrg_cell_raw_ = false;
        iw_cache_valid_ = false;
        have_idmrg_superblock_ = false;
        have_vms_snapshot_ = false;
        have_vumps_snapshot_ = false;
        have_vumps_exc_env_ = false;
        }

    static std::string
    join_strings(std::vector<std::string> const& v)
        {
        std::string out;
        for (size_t k=0;k<v.size();++k) { if (k) out += ", "; out += v.at(k); }
        return out;
        }

    // A QN as "Nf=3, Sz=0", listing only its active components.
    static std::string
    qn_string(QN const& q)
        {
        std::string out;
        for (auto const& qv : q.store())
            {
            if (!isActive(qv)) continue;
            if (!out.empty()) out += ", ";
            out += tinyformat::format("%s=%d",std::string(qv.name().c_str()),qv.val());
            }
        return out.empty() ? std::string("(no charge)") : out;
        }

    std::string
    sector_string() const
        {
        std::string out;
        for (auto const& sq : sector_)
            {
            if (!out.empty()) out += ", ";
            out += tinyformat::format("%s=%d",sq.first,sq.second);
            }
        return out.empty() ? std::string("(no sector)") : out;
        }

    static std::string
    term_string(MOTerm const& t)
        {
        std::string out;
        for (auto const& f : t.factors)
            out += tinyformat::format("%s%s(%d)",out.empty()?"":"*",f.name,f.site);
        return out.empty() ? std::string("(empty term)") : out;
        }

    // True if every active component of q is zero. Spelled out rather than
    // compared against QN(), whose own operator== is not a "same charge"
    // test between differently-populated QNs.
    static bool
    qn_is_zero(QN const& q)
        {
        for (auto const& qv : q.store()) if (isActive(qv) && qv.val()!=0) return false;
        return true;
        }

    // The charge a named single-site operator carries, inferred from its
    // matrix elements on the *dense* site set plus the QN labels the sector
    // grading gives each local basis state. Returns false if the operator
    // has no definite charge at all -- Sx on Sz-conserving spin sites is
    // the standing example: its nonzero elements raise *and* lower.
    //
    // The reason this reads dense matrix elements instead of just calling
    // flux(sites_.op(name,i)): for exactly those non-definite operators,
    // building them on QN-carrying indices aborts the process from inside
    // ITensor::set ("cannot set element with flux different from ITensor
    // flux") rather than throwing anything catchable. Confirmed directly.
    bool
    op_charge(std::string const& name, int site, QN& out) const
        {
        auto O = dense_sites_.op(name,site);
        auto sd = dense_sites_(site);
        int d = dim(sd);
        bool first = true;
        QN f;
        for (int a=1;a<=d;a++)
        for (int b=1;b<=d;b++)
            {
            // Site operators are built as ITensor(dag(s),prime(s)), i.e.
            // unprimed = in, primed = out (see sites/*.h), so element
            // (a,b) maps basis state a to basis state b.
            if (std::abs(eltC(O,sd(a),prime(sd)(b))) < 1e-12) continue;
            QN delta = qn(sites_(site)(b)) - qn(sites_(site)(a));
            if (first) { f = delta; first = false; }
            else if (!qn_is_zero(delta-f)) return false;
            }
        out = f; // an identically-zero operator carries no charge at all
        return true;
        }

    // Sector-mode normalization of a term list: expand Sx/Sy into ladder
    // operators and cancel the strings that only conserve the sector as a
    // sum (the textbook Sx.Sx+Sy.Sy Heisenberg case -- see mo_terms.h's
    // own comment for why the cancellation has to happen here rather than
    // being left to AutoMPO), then reject whatever is left that still does
    // not conserve it, by name, before ITensor can abort over it.
    // Dense d x d matrix of a single-site operator, in op_charge()'s own
    // convention: element (a,b) is the amplitude taking basis state a to
    // basis state b.
    std::vector<Cplx>
    site_matrix(std::string const& name, int site) const
        {
        auto O = dense_sites_.op(name,site);
        auto sd = dense_sites_(site);
        int d = dim(sd);
        std::vector<Cplx> m(d*d,Cplx(0.,0.));
        for (int a=1;a<=d;a++)
        for (int b=1;b<=d;b++)
            m[(a-1)*d+(b-1)] = eltC(O,sd(a),prime(sd)(b));
        return m;
        }

    // True when the product of the named operators on one site, written
    // left to right and so acting rightmost first, is the zero matrix
    // (Cdag*Cdag on a fermion site). The same composition sector_terms()
    // makes inline, for apply_charged_terms().
    bool
    same_site_product_vanishes(int site, std::vector<std::string> const& names) const
        {
        int d = dim(dense_sites_(site));
        std::vector<Cplx> comp(d*d,Cplx(0.,0.));
        for (int a=0;a<d;a++) comp[a*d+a] = Cplx(1.,0.);
        for (auto it=names.rbegin();it!=names.rend();++it)
            {
            auto m = site_matrix(*it,site);
            std::vector<Cplx> prod(d*d,Cplx(0.,0.));
            for (int a=0;a<d;a++)
            for (int c=0;c<d;c++)
                {
                Cplx acc(0.,0.);
                for (int b=0;b<d;b++) acc += comp[a*d+b]*m[b*d+c];
                prod[a*d+c] = acc;
                }
            comp = prod;
            }
        double nrm = 0.;
        for (auto const& z : comp) nrm += std::norm(z);
        return nrm < 1e-24;
        }

    // Can a single site of this SiteSet carry a charge change of `delta`
    // at all? (i.e. is there a pair of basis states whose QNs differ by
    // it) A fermionic site holds 0 or 1 particle, so it can do -1, 0, +1
    // and nothing else.
    bool
    site_delta_representable(int site, QN const& delta) const
        {
        auto s = sites_(site);
        int d = dim(s);
        for (int a=1;a<=d;a++)
        for (int b=1;b<=d;b++)
            if (qn_is_zero(qn(s(b))-qn(s(a))-delta)) return true;
        return false;
        }

    std::vector<MOTerm>
    sector_terms(std::vector<MOTerm> const& terms) const
        {
        auto raw = combine_terms(expand_xy_terms(dense_sites_,terms));
        // Same-site factors, before the net-charge check below. That check
        // sums each term's charge over ALL its factors, so a term that is
        // net-neutral could still pile an impossible charge onto ONE site
        // -- Cdag(0) C(1) Cdag(0) C(1), which the four-point correlator
        // produces as a matter of course, is net zero but +2 on site 0.
        // AutoMPO then aborted the whole process ("Index does not contain
        // given QN block"), uncatchably, since ITensor's Error() calls
        // abort(). Such a product is usually identically zero by Pauli
        // exclusion (mode="ED" answers 0), so drop those terms outright
        // and raise a catchable error only for the ones that are not.
        std::vector<MOTerm> out;
        for (auto const& t : raw)
            {
            std::map<int,std::vector<std::string>> by_site;
            for (auto const& f : t.factors) by_site[f.site].push_back(f.name);
            bool vanishes = false;
            for (auto const& kv : by_site)
                {
                int site = kv.first;
                auto const& names = kv.second;
                if (names.size()<2) continue;
                int d = dim(dense_sites_(site));
                // composite of the same-site factors: written left to
                // right, the rightmost acts first, so with the (in,out)
                // element convention above the matrices multiply in
                // reverse order
                std::vector<Cplx> comp(d*d,Cplx(0.,0.));
                for (int a=0;a<d;a++) comp[a*d+a] = Cplx(1.,0.);
                for (auto it=names.rbegin();it!=names.rend();++it)
                    {
                    auto m = site_matrix(*it,site);
                    std::vector<Cplx> prod(d*d,Cplx(0.,0.));
                    for (int a=0;a<d;a++)
                    for (int c=0;c<d;c++)
                        {
                        Cplx acc(0.,0.);
                        for (int b=0;b<d;b++) acc += comp[a*d+b]*m[b*d+c];
                        prod[a*d+c] = acc;
                        }
                    comp = prod;
                    }
                double nrm = 0.;
                for (auto const& z : comp) nrm += std::norm(z);
                if (nrm < 1e-24) { vanishes = true; break; }
                // not zero: is the charge it accumulates on this site one
                // the site can actually carry?
                QN acc;
                bool ok = true;
                for (auto const& nm : names)
                    {
                    QN q;
                    if (!op_charge(nm,site,q)) { ok = false; break; }
                    acc = acc + q;
                    }
                if (ok && !site_delta_representable(site,acc))
                    throw std::invalid_argument(tinyformat::format(
                        "Conserved-sector mode (%s): the term %s applies "
                        "several operators to site %d that together change "
                        "its charge by %s, which a single site cannot carry. "
                        "(Without a sector this is built and evaluated "
                        "normally; here it would abort inside ITensor.)",
                        sector_string(),term_string(t),site,qn_string(acc)));
                }
            if (!vanishes) out.push_back(t);
            }
        for (auto const& t : out)
            {
            QN total;
            for (auto const& f : t.factors)
                {
                QN q;
                if (!op_charge(f.name,f.site,q))
                    throw std::invalid_argument(tinyformat::format("Conserved-sector mode (%s): operator \"%s\" "
                          "at site %d carries no definite charge, so no operator "
                          "containing it can be built while a sector is set. Write the "
                          "model with S+/S- (or Cdag/C) instead, or clear the sector.",
                          sector_string(),f.name,f.site));
                total = total + q;
                }
            if (!qn_is_zero(total))
                throw std::invalid_argument(tinyformat::format("Conserved-sector mode (%s): the term %s changes "
                      "the conserved quantum numbers by %s -- every operator built on a "
                      "chain with a sector set must conserve them. (Terms are named after "
                      "the exact Sx/Sy -> S+/S- expansion and the cancellation of strings "
                      "that only conserve the sector as a sum, so this may not be spelled "
                      "the way it was written.)",
                      sector_string(),term_string(t),qn_string(total)));
            }
        return out;
        }

    // `up_out`: the unit-scale factor the MPO was built at (to_mpo_unit()),
    // read off the AutoMPO actually built -- after sector_terms() in sector
    // mode -- which is what set_hamiltonian() takes its solver scale from.
    MPO
    mpo_from_terms(std::vector<MOTerm> const& terms, double* up_out = nullptr) const
        {
        if (!has_sector_) return build_mpo(sites_,terms,mpomaxm_,up_out);
        return build_mpo(sites_,sector_terms(terms),mpomaxm_,up_out);
        }

    AutoMPO
    ampo_from_terms(std::vector<MOTerm> const& terms) const
        {
        if (!has_sector_) return build_ampo(sites_,terms);
        return build_ampo(sites_,sector_terms(terms));
        }

    // The spin label of the site at position k (from 0) in this sector, 0
    // when the sector was set without labels
    int
    site_spin(int k) const { return sector_spins_.empty() ? 0 : sector_spins_.at(k); }

    // The modulus of a conserved quantity that is defined modulo n, as the
    // fermion parity Pf or the clock charge T, and 0 for an additive one
    int
    modulus_of(std::string const& name) const
        {
        for (int t : site_types_)
            {
            int m = charge_modulus(name,t);
            if (m>0) return m;
            }
        return 0;
        }

    // The charge basis state `st` of site `i` carries, as a plain integer
    // per conserved quantity (same order as sector_), 0 to n-1 for one that
    // is defined modulo n.
    std::vector<int>
    state_charge(int i, int st) const
        {
        auto q = qn(sites_(i)(st));
        std::vector<int> out;
        out.reserve(sector_.size());
        for (auto const& sq : sector_) out.push_back(q.val(sq.first));
        return out;
        }

    // One per-site basis-state assignment whose charges add up to exactly
    // the requested sector: both the reachability check
    // set_conserved_sector() runs (so an impossible target errors at
    // request time rather than mid-sweep) and the arrangement sector_mps()
    // starts DMRG from.
    //
    // A small dynamic program over reachable partial charges rather than a
    // greedy fill, because with more than one conserved quantity -- a
    // Hubbard chain at fixed Nf *and* Sz -- greedy choices dead-end. Each
    // layer keeps one representative per distinct partial charge, so its
    // size is bounded by the number of reachable charge tuples, not by the
    // number of assignments.
    std::vector<int>
    sector_state_plan() const
        {
        int N = sites_.length();
        int nq = int(sector_.size());
        // per-site reachable charge range, used to prune partial sums that
        // can no longer reach the target
        std::vector<std::vector<int>> smin(N+2,std::vector<int>(nq,0)),
                                      smax(N+2,std::vector<int>(nq,0));
        for (int i=N;i>=1;--i)
            {
            std::vector<int> lo(nq,0), hi(nq,0);
            for (int st=1;st<=dim(sites_(i));++st)
                {
                auto c = state_charge(i,st);
                for (int k=0;k<nq;k++)
                    {
                    if (st==1) { lo[k] = hi[k] = c[k]; }
                    else { lo[k] = std::min(lo[k],c[k]); hi[k] = std::max(hi[k],c[k]); }
                    }
                }
            for (int k=0;k<nq;k++)
                {
                smin[i][k] = lo[k] + smin[i+1][k];
                smax[i][k] = hi[k] + smax[i+1][k];
                }
            }
        std::vector<int> target, mod;
        target.reserve(nq);
        for (auto const& sq : sector_)
            {
            target.push_back(sq.second);
            mod.push_back(modulus_of(sq.first));
            }

        struct Node { std::vector<int> charge; int prev; int state; };
        std::vector<std::vector<Node>> layers(N+1);
        layers[0].push_back(Node{std::vector<int>(nq,0),-1,0});
        for (int i=1;i<=N;i++)
            {
            std::map<std::vector<int>,int> seen;
            for (size_t pi=0;pi<layers[i-1].size();++pi)
                {
                auto const& node = layers[i-1].at(pi);
                for (int st=1;st<=dim(sites_(i));++st)
                    {
                    auto c = state_charge(i,st);
                    std::vector<int> partial(nq);
                    bool ok = true;
                    for (int k=0;k<nq;k++)
                        {
                        partial[k] = node.charge.at(k) + c.at(k);
                        if (mod[k]>0) // no range to prune with before the end
                            {
                            partial[k] %= mod[k];
                            if (i==N && partial[k]!=target[k]) { ok = false; break; }
                            continue;
                            }
                        // can the remaining sites still close the gap?
                        if (partial[k]+smin[i+1][k] > target[k]) { ok = false; break; }
                        if (partial[k]+smax[i+1][k] < target[k]) { ok = false; break; }
                        }
                    if (!ok) continue;
                    if (seen.count(partial)) continue; // one representative is enough
                    seen.emplace(partial,int(layers[i].size()));
                    layers[i].push_back(Node{partial,int(pi),st});
                    }
                }
            if (layers[i].empty())
                throw std::invalid_argument(tinyformat::format("Chain::set_conserved_sector: no state of this "
                      "chain has %s -- the requested sector is empty",sector_string()));
            }
        // the final layer was pruned to exactly the target
        std::vector<int> plan(N,1);
        int at = 0;
        for (int i=N;i>=1;--i)
            {
            auto const& node = layers[i].at(at);
            plan[i-1] = node.state;
            at = node.prev;
            }
        return plan;
        }

    // `k` in-sector product states: half of them permutations of the one
    // plan of sector_state_plan() (sector_permuted_arrangements, the plan
    // first), and half drawn from all product states of the sector
    // (sector_uniform_arrangements), as pyitensor/sector.py's
    // sector_state_arrangements. The drawn half reaches every charge that
    // H may conserve and the sector does not fix: at even Nf on native
    // spinful sites the plan has only empty and doubly occupied sites, so
    // no permutation had a singly occupied site, every summand had
    // 2Sz=0, and a Hubbard chain in a field at n=4, Nf=4 stayed 0.02 to
    // 0.75 above sector ED with no warning. The start alone is not
    // enough: gs_energy() also runs a fresh sector solve at full maxm_
    // from the first sweep (see the comment there).
    std::vector<std::vector<int>>
    sector_state_arrangements(int k) const
        {
        std::mt19937 rng(sector_seed_base_ + unsigned(sector_draws_++));
        int h = std::max(1,k/2);
        auto out = sector_permuted_arrangements(h,rng);
        if (k>h)
            {
            auto uni = sector_uniform_arrangements(k-h,rng);
            out.insert(out.end(),uni.begin(),uni.end());
            }
        return out;
        }

    // `k` product states of the sector, stratified by the charges the
    // sites carry and the sector does not fix (the S^z of a Hubbard chain
    // at fixed Nf): each draw picks one reachable value of those charges
    // uniformly, then a product state uniformly among those of the sector
    // with that value. Each draw walks the sites from the left and takes
    // the state of a site with probability proportional to the number of
    // ways the remaining sites can complete the target (pyitensor/
    // sector.py's _completion_weights). Drawn uniformly over the product
    // states alone, an extreme value is rare: 2Sz=-5 at n=6, Nf=5 is 6 of
    // the 792 product states, and the solve stopped at 2Sz=-3, 3.3e-4
    // above the ground state, in 4 of 6 starts.
    std::vector<std::vector<int>>
    sector_uniform_arrangements(int k, std::mt19937& rng) const
        {
        int N = sites_.length();
        std::vector<std::string> names;
        std::vector<int> target, mod;
        for (auto const& sq : sector_)
            {
            names.push_back(sq.first);
            target.push_back(sq.second);
            mod.push_back(modulus_of(sq.first));
            }
        std::set<std::string> all;
        for (int i=0;i<N;i++)
            for (auto const& nm : site_qn_names(site_types_.at(i),site_spin(i)))
                all.insert(nm);
        for (auto const& nm : all)
            if (std::find(names.begin(),names.end(),nm)==names.end()) names.push_back(nm);
        int nq = int(names.size());
        mod.resize(nq,0);
        // read off the site types, since a site index holds the charges of
        // the sector only
        std::vector<std::vector<std::vector<int>>> charges(N+1);
        for (int i=1;i<=N;i++)
            for (int st=1;st<=int(dim(sites_(i)));++st)
                {
                std::vector<int> c;
                for (int k=0;k<nq;k++)
                    c.push_back(site_charge(site_types_.at(i-1),site_spin(i-1),names[k],st));
                charges[i].push_back(c);
                }
        auto add = [nq,&mod](std::vector<int> const& a, std::vector<int> const& b)
            {
            std::vector<int> c(nq);
            for (int q=0;q<nq;q++) c[q] = mod[q]>0 ? (a[q]+b[q])%mod[q] : a[q]+b[q];
            return c;
            };
        std::vector<std::set<std::vector<int>>> left(N+2);
        left[1].insert(std::vector<int>(nq,0));
        for (int i=1;i<=N;i++)
            for (auto const& p : left[i])
                for (auto const& c : charges[i]) left[i+1].insert(add(p,c));
        std::vector<std::vector<int>> targets; // full tuples in the sector
        for (auto const& t : left[N+1])
            if (std::equal(target.begin(),target.end(),t.begin())) targets.push_back(t);
        std::map<std::vector<int>,std::vector<std::map<std::vector<int>,double>>> cache;
        auto weights = [&](std::vector<int> const& t) -> std::vector<std::map<std::vector<int>,double>> const&
            {
            auto it = cache.find(t);
            if (it!=cache.end()) return it->second;
            std::vector<std::map<std::vector<int>,double>> w(N+2);
            w[N+1][t] = 1.0;
            for (int i=N;i>=1;--i)
                {
                double top = 0.0;
                for (auto const& p : left[i])
                    {
                    double s = 0.0;
                    for (auto const& c : charges[i])
                        {
                        auto jt = w[i+1].find(add(p,c));
                        if (jt!=w[i+1].end()) s += jt->second;
                        }
                    if (s>0.0) { w[i][p] = s; top = std::max(top,s); }
                    }
                for (auto& kv : w[i]) kv.second /= top; // only ratios are used
                }
            return cache.emplace(t,std::move(w)).first->second;
            };
        std::vector<std::vector<int>> out;
        if (targets.empty()) return out;
        for (int r=0;r<k;r++)
            {
            auto const& t = targets.at(std::uniform_int_distribution<size_t>(0,targets.size()-1)(rng));
            auto const& w = weights(t);
            std::vector<int> p(nq,0), plan(N,1);
            for (int i=1;i<=N;i++)
                {
                std::vector<double> ws;
                for (auto const& c : charges[i])
                    {
                    auto it = w[i+1].find(add(p,c));
                    ws.push_back(it==w[i+1].end() ? 0.0 : it->second);
                    }
                std::discrete_distribution<int> pick(ws.begin(),ws.end());
                int st = pick(rng);
                plan[i-1] = st+1;
                p = add(p,charges[i].at(st));
                }
            out.push_back(plan);
            }
        return out;
        }

    // `k` permutations of sector_state_plan()'s plan, the plan first.
    std::vector<std::vector<int>>
    sector_permuted_arrangements(int k, std::mt19937& rng) const
        {
        auto base = sector_state_plan();
        int N = int(base.size());
        // site positions by type code and spin label: a permutation inside
        // one group keeps every charge
        std::map<std::pair<int,int>,std::vector<int>> positions;
        for (int i=0;i<N;i++)
            positions[{site_types_.at(i),site_spin(i)}].push_back(i);
        std::vector<std::vector<int>> out;
        out.push_back(base); // the deterministic plan is always one of them
        for (int r=1;r<k;r++)
            {
            auto plan = base;
            for (auto const& kv : positions)
                {
                auto pos = kv.second;
                std::vector<int> vals;
                for (auto i : pos) vals.push_back(base.at(i));
                std::shuffle(vals.begin(),vals.end(),rng);
                for (size_t j=0;j<pos.size();++j) plan[pos.at(j)] = vals.at(j);
                }
            // Every site then takes a random state among those with the
            // same conserved charges as the one it holds: the sector is
            // unchanged, and a quantity the sector does not fix (the S^z
            // of a Hubbard chain at fixed Nf) is no longer pinned to the
            // value of the plan. A permutation alone keeps the multiset of
            // local states, so every summand had the S^z of the plan, and
            // a solve whose H conserves S^z could not leave it: a native
            // Hubbard chain at Nf=3 with a field returned the lowest state
            // of 2Sz=+1, -1.6350434280, for the -1.9235378423 of 2Sz=-1.
            for (int i=0;i<N;i++)
                {
                auto q = state_charge(i+1,plan[i]);
                std::vector<int> same;
                for (int st=1;st<=int(dim(sites_(i+1)));st++)
                    if (state_charge(i+1,st)==q) same.push_back(st);
                if (same.size()>1)
                    plan[i] = same.at(std::uniform_int_distribution<size_t>(0,same.size()-1)(rng));
                }
            out.push_back(plan);
            }
        return out;
        }

    // A bond-dimension-1 product MPS in the requested sector, from a
    // per-site basis-state assignment. Mirrors ITensor's own
    // init_tensors() (mps.cc, backing MPS(InitState)) -- the QN-carrying
    // Link indices are the reason this cannot be assembled from plain
    // dim-1 links the way build_product_state() does: an ITensor's indices
    // are either all QN-carrying or all dense, never mixed. Taking the
    // basis states as IndexVals rather than names (which is all InitState
    // itself stores) avoids needing a per-site-type table of state names.
    MPS
    sector_product_mps(std::vector<int> const& states) const
        {
        int N = sites_.length();
        auto a = std::vector<Index>(N+1);
        auto qa = std::vector<QN>(N+1); // qa[i] = QN on the i-th bond
        for (int i=1;i<=N;i++) qa[0] -= qn(sites_(i)(states.at(i-1)))*In;
        for (int i=1;i<=N;i++) // zero total divergence, solve bond by bond
            qa[i] = Out*(-qa[i-1]*In - qn(sites_(i)(states.at(i-1))));
        for (int i=1;i<N;i++) a[i] = Index(qa[i],1,tinyformat::format("Link,l=%d",i));
        MPS psi(N);
        if (N==1) { psi.set(1,setElt(sites_(1)(states.at(0)))); }
        else
            {
            psi.set(1,setElt(sites_(1)(states.at(0)),a[1](1)));
            for (int i=2;i<N;i++)
                psi.set(i,setElt(dag(a[i-1])(1),sites_(i)(states.at(i-1)),a[i](1)));
            psi.set(N,setElt(dag(a[N-1])(1),sites_(N)(states.at(N-1))));
            }
        psi.leftLim(0); // MPS(InitState)'s own convention: OC at site 1
        psi.rightLim(2);
        return psi;
        }

    // The sector-mode counterpart of randomMPS(sites_,m): a normalized sum
    // of random in-sector product states. Every summand has the same
    // (correct) flux, so the sum does too; bond dimension is bounded by
    // the number of summands, and two-site DMRG grows it from there the
    // same way it does from a randomMPS start. Measured to reach the same
    // energy as the dense/randomMPS path to twelve digits on a Heisenberg
    // chain (see get_sites.h's comment).
    MPS
    sector_mps(int m, std::vector<std::vector<int>> const& first={}) const
        {
        // more product states than the bond dimension, distinct only, and
        // the truncating sum mixes them, as pyitensor/sector.py's sector_mps
        // does; capped at 48 product states here, which keeps the sum cheap
        // at a large maxm
        int k = std::min(4*std::max(1,m)+8,48);
        // random coefficients, as pyitensor/sector.py's sector_mps has: an
        // equal-weight sum of product states can be an exact eigenstate of
        // a symmetric H, which a sweep never leaves. With the draws varied
        // per session, a 4-site hopping chain at Nf=2 stopped at such a
        // state (<c0^dag c3> = -0.5, test_audit_2026_08_regressions.py's
        // test_sector_correlation_matrix_default_mode_works)
        std::mt19937 crng(sector_seed_base_ + 7919u*unsigned(sector_draws_));
        std::normal_distribution<double> normal(0.0,1.0);
        auto plans = sector_state_arrangements(k);
        plans.insert(plans.begin(),first.begin(),first.end());
        std::vector<MPS> parts;
        parts.reserve(plans.size());
        std::set<std::vector<int>> seen;
        for (auto const& plan : plans)
            {
            if (!seen.insert(plan).second) continue;
            auto psi = sector_product_mps(plan);
            // the plans of first hold 90 percent of the weight, as in
            // pyitensor/sector.py
            double c = normal(crng);
            if (seen.size()<=first.size())
                c = 3*std::sqrt(double(plans.size())/first.size());
            psi.ref(1) *= c;
            parts.push_back(psi);
            }
        MPS psi = (parts.size()==1) ? parts.front()
                                    : sum(parts,{"Cutoff",1e-14,"MaxDim",std::max(1,m)});
        psi.normalize();
        return psi;
        }

    // Refuse a code path that assembles tensors by hand -- dense Link
    // indices (METTS product states, iDMRG/VUMPS environments) or bond
    // gates summed before their fluxes agree (TEBD). An ITensor's indices
    // are either all QN-carrying or all dense, and tensors of different
    // flux cannot be added, so such a path does not merely give a wrong
    // answer under sector mode: it fails inside ITensor with a message
    // about indices or fluxes. Better to say so.
    //
    // Not a general statement about time evolution or correlators -- both
    // TDVP variants and every AutoMPO-based path work under a sector, as
    // long as the operators involved conserve it.
    void
    reject_sector(char const* what) const
        {
        if (!has_sector_) return;
        throw std::invalid_argument(tinyformat::format("Chain::%s does not support "
              "conserved-sector mode (%s): this code path assembles tensors that are "
              "dense or of mixed flux by construction. Clear the sector with "
              "set_conserved_sector() first (or, for time evolution, use the default "
              "tevol_method=\"TDVP\", which does support it).",
              what,sector_string()));
        }

    // Check an MPS actually came out in the requested sector. Cheap (the
    // flux is read off the tensors, not measured), and it is the one thing
    // that would silently produce a wrong answer if any of the above were
    // subtly wrong.
    void
    check_sector(MPS const& psi, char const* where) const
        {
        if (!has_sector_) return;
        auto q = totalQN(psi);
        for (auto const& sq : sector_)
            if (q.val(sq.first) != sq.second)
                throw std::runtime_error(tinyformat::format("Chain::%s: the state is in sector %s, not the "
                      "requested %s",where,qn_string(q),sector_string()));
        }

    // check_sector() for a total charge known before the state is built
    void
    check_sector_total(QN const& q, char const* where) const
        {
        for (auto const& sq : sector_)
            if (q.val(sq.first) != sq.second)
                throw std::runtime_error(tinyformat::format("Chain::%s: the state is in sector %s, not the "
                      "requested %s",where,qn_string(q),sector_string()));
        }

    // The checks of a list of (left, site, right) arrays against a site set
    void
    check_array_shapes(std::vector<std::vector<Cplx>> const& data,
                       std::vector<std::vector<int>> const& shapes,
                       SiteSet const& S, char const* where) const
        {
        int N = S.length();
        if ((int)data.size()!=N || (int)shapes.size()!=N)
            throw std::invalid_argument(tinyformat::format("Chain::%s: one array per site is needed",where));
        for (int j=0;j<N;j++)
            {
            if (shapes[j].size()!=3)
                throw std::invalid_argument(tinyformat::format("Chain::%s: every array must be (left, site, right)",where));
            if (shapes[j][1]!=dim(S.si(j+1)))
                throw std::invalid_argument(tinyformat::format("Chain::%s: an array has the wrong site dimension",where));
            if ((long)data[j].size()!=(long)shapes[j][0]*shapes[j][1]*shapes[j][2])
                throw std::invalid_argument(tinyformat::format("Chain::%s: an array does not match its shape",where));
            if (j>0 && shapes[j][0]!=shapes[j-1][2])
                throw std::invalid_argument(tinyformat::format("Chain::%s: neighbouring bond dimensions differ",where));
            }
        if (shapes[0][0]!=1 || shapes[N-1][2]!=1)
            throw std::invalid_argument(tinyformat::format("Chain::%s: the open ends must have dimension 1",where));
        }

    // Two site indices with the same QN blocks (or both dense, of one
    // dimension): what replaceSiteInds() between them needs, which
    // otherwise aborts inside ITensor or contracts a QN state with a dense
    // one (the segmentation fault of innerC, 2026-12-19).
    static bool
    same_qn_blocks(Index const& s, Index const& t)
        {
        if (dim(s)!=dim(t) || hasQNs(s)!=hasQNs(t)) return false;
        if (!hasQNs(s)) return true;
        if (dir(s)!=dir(t) || nblock(s)!=nblock(t)) return false;
        for (long b=1;b<=nblock(s);++b)
            if (!(qn(s,b)==qn(t,b)) || blocksize(s,b)!=blocksize(t,b)) return false;
        return true;
        }

    // A state whose site indices are not those of the operator it meets
    // (a state of another chain, of a copy of this chain, or of another
    // conserved-sector setting, even the same sector set again) aborts
    // inside ITensor (findIndex, applyMPO's Error()), which Python cannot
    // catch. These refuse it with a ValueError instead, with the message
    // of "python" (pyitensor/chain.py's _check_wf_sites). ITensor matches
    // the bra of innerC(x,A,y) and both states of innerC(x,y) itself, so
    // only a ket is checked (2026-12-10 audit).
    void
    require_sites(MPS const& psi, char const* where) const
        {
        bool same = (length(psi)==sites_.length());
        for (int j=1; same && j<=length(psi); ++j)
            same = hasIndex(psi(j),sites_(j));
        if (!same) throw_foreign_sites(where);
        }

    void
    require_sites(MPO const& A, MPS const& psi, char const* where) const
        {
        bool same = (length(psi)==length(A));
        for (int j=1; same && j<=length(psi); ++j)
            same = length(commonInds(inds(A(j)),inds(psi(j))))>0;
        if (!same) throw_foreign_sites(where);
        }

    // The operands of a sum must share their site indices with each other
    // (ITensor's operator+= aborts otherwise, 2026-12-13 audit). They are
    // compared with each other, not with sites_, so states promoted to the
    // dense sites still add while the chain is in a sector.
    void
    require_same_sites(MPS const& a, MPS const& b, char const* where) const
        {
        bool same = (length(a)==length(b));
        for (int j=1; same && j<=length(a); ++j)
            same = hasIndex(b(j),siteIndex(a,j));
        if (!same) throw_foreign_sites(where);
        }

    [[noreturn]] void
    throw_foreign_sites(char const* where) const
        {
        throw std::invalid_argument(tinyformat::format("Chain::%s: this "
              "wavefunction belongs to a different site set than the chain "
              "currently has (a state of another chain, of a copy of this "
              "chain, or of another conserved-sector setting). Rebuild it "
              "on this chain; a state of another sector converts with "
              "promote_mps() after promote_to_dense().",where));
        }

    // v2's plain "MPS(sites_)" (no InitState) doesn't carry over as a bare
    // MPS(SiteSet)/InitState-based product state: with sites_ built
    // ConserveQNs=false (see get_sites.h's comment for why), a *product*
    // starting state (every tensor bond dimension 1, e.g. all sites in
    // their first basis state) leaves DMRG's local two-site Davidson step
    // completely unable to find the true, entangled ground state -- the
    // classic "DMRG stuck at an exact product eigenstate" trap, confirmed
    // directly (a Heisenberg chain from this kind of start converges to
    // the trivial product energy no matter how large a noise term is
    // added; the same Hamiltonian from an actual random MPS converges to
    // the correct, entangled ground state immediately). randomMPS(sites_,m)
    // (m = maxm_, i.e. the wavefunction's own target bond dimension) is
    // what actually reproduces v2's effective behavior of an unconstrained
    // search that isn't trapped at a symmetric starting point.
    // A normalized random MPS of bond dimension at most m, real Gaussian
    // tensors drawn from gen, in left-canonical-to-site-1 gauge.
    MPS
    seeded_random_mps(int m, std::mt19937_64& gen) const
        {
        std::normal_distribution<double> normal(0.0,1.0);
        int n = sites_.length();
        std::vector<long> left(n+1,1);
        for (int j=1;j<n;j++)
            {
            double grow = (double)left[j-1]*dim(sites_(j));
            long tail = 1;
            for (int k=j+1;k<=n && tail<m;k++) tail *= dim(sites_(k));
            left[j] = (long)std::min<double>({(double)m,grow,(double)tail});
            }
        std::vector<Index> links(n+1);
        for (int j=1;j<n;j++)
            links[j] = Index(left[j],TagSet("Link,l="+std::to_string(j)));
        MPS psi(sites_);
        for (int j=1;j<=n;j++)
            {
            ITensor T;
            if (n==1) T = ITensor(sites_(j));
            else if (j==1) T = ITensor(sites_(j),links[j]);
            else if (j==n) T = ITensor(links[j-1],sites_(j));
            else T = ITensor(links[j-1],sites_(j),links[j]);
            T.generate([&]() { return normal(gen); });
            psi.ref(j) = T;
            }
        psi.position(1);
        psi.normalize();
        return psi;
        }

    // The pair identity of doubled_identity_mps() (q<0) or
    // sector_identity_mps(q) (q>=0), built tensor by tensor.
    MPS
    pair_charge_identity(int q) const
        {
        reject_sector("the vectorized identity");
        int n = sites_.length();
        if (n%2) throw std::invalid_argument("the vectorized identity needs a doubled chain, "
                                             "an even number of sites");
        int npair = n/2;
        int nq = q<0 ? 1 : q+1; // counter dimension between pairs
        MPS psi(n);
        Index left;
        for (int p=0;p<npair;p++)
            {
            int a = 2*p+1, b = 2*p+2;
            auto sa = sites_.si(a), sb = sites_.si(b);
            int d = dim(sa);
            if (dim(sb)!=d) throw std::invalid_argument("the vectorized identity: the two sites "
                                                        "of a pair have different dimensions");
            bool last = (p==npair-1);
            int nin = (p==0) ? 1 : nq;
            int nout = last ? 1 : nq;
            auto in = Index(nin*d,TagSet("Link,l="+std::to_string(a)));
            Index right;
            if (!last) right = Index(nout,TagSet("Link,l="+std::to_string(b)));
            auto A = left ? ITensor(left,sa,in) : ITensor(sa,in);
            auto B = right ? ITensor(in,sb,right) : ITensor(in,sb);
            for (int k=0;k<nin;k++)
                for (int st=0;st<d;st++)
                    {
                    if (left) A.set(left=k+1,sa=st+1,in=k*d+st+1,1.0);
                    else A.set(sa=st+1,in=k*d+st+1,1.0);
                    int total = k+st;
                    if (q<0)
                        {
                        if (right) B.set(in=k*d+st+1,sb=st+1,right=1,1.0);
                        else B.set(in=k*d+st+1,sb=st+1,1.0);
                        }
                    else if (last && total==q) B.set(in=k*d+st+1,sb=st+1,1.0);
                    else if (!last && total<=q) B.set(in=k*d+st+1,sb=st+1,right=total+1,1.0);
                    }
            psi.set(a,A);
            psi.set(b,B);
            left = right;
            }
        psi.leftLim(0);
        psi.rightLim(n+1);
        return psi;
        }

    MPS
    default_mps() const { return default_mps(maxm_); }

    // Same, at an explicit bond dimension -- used by gs_energy() so that
    // a ramped schedule builds its random starting state directly at the
    // ramp's first maxdim instead of at the full maxm_.
    MPS
    default_mps(int m) const
        {
        // Sector mode cannot use randomMPS at all: randomMPS(SiteSet)
        // refuses to guess a sector under QNs, and this ITensor has no
        // randomMPS(InitState,m>1) (both are hard Errors in mps.cc).
        if (has_sector_) return sector_mps(m<1?1:m);
        return randomMPS(sites_,m<1?1:m);
        }

    // -- METTS helpers (Chain::metts_vev, public, above) --

    // A CPS (classical product state: bond dimension 1 throughout) built
    // from per-site rank-1 ITensors over each site's bare physical index
    // (no Link legs yet). Fresh dim-1 Link indices are attached here via
    // setElt() -- the same "outer product with a one-hot tensor" idiom
    // MPS's own init_tensors() (mps.cc, backing the MPS(InitState)
    // constructor) uses to build a product state from named basis
    // states, generalized here to an arbitrary per-site vector (a
    // METTS collapse outcome is a diagHermitian() eigenvector, not
    // necessarily one of a site type's named states). leftLim/rightLim
    // are set to match MPS(InitState)'s own convention (orthogonality
    // center at site 1) since a bond-dimension-1 chain is trivially
    // canonical everywhere once each site vector is unit-normalized (true
    // here: every vector handed in is either a diagHermitian()
    // eigenvector or built from one).
    MPS
    build_product_state(std::vector<ITensor> const& site_vectors) const
        {
        reject_sector("build_product_state"); // dense links below (METTS)
        int N = sites_.length();
        MPS psi(N);
        std::vector<Index> links;
        links.reserve(N-1);
        for (int k=1; k<N; ++k) links.push_back(Index(1,TagSet("Link,l="+std::to_string(k))));
        for (int i=1; i<=N; ++i)
            {
            ITensor T = site_vectors[i-1];
            if (i>1) T *= setElt(links[i-2](1));
            if (i<N) T *= setElt(links[i-1](1));
            psi.set(i,T);
            }
        psi.leftLim(0);
        psi.rightLim(2);
        return psi;
        }

    // Per-(opname,site) diagHermitian() result, cached by
    // metts_build_eigcache() below so random_cps()/collapse_to_cps()
    // don't recompute the same site operator's eigendecomposition from
    // scratch at every one of a METTS run's nwarmup+nsamples iterations
    // -- a given (opname,i)'s eigenbasis never changes across the whole
    // sampling run. D (the eigenvalue tensor diagHermitian also produces)
    // is never read anywhere in this file, so only U and its eig index
    // are kept.
    struct MettsEigBasis { ITensor U; Index eig; };
    using MettsEigCache = std::map<std::pair<std::string,int>,MettsEigBasis>;

    MettsEigCache
    metts_build_eigcache(std::vector<std::string> const& basis_ops) const
        {
        MettsEigCache cache;
        int N = sites_.length();
        for (auto const& opname : basis_ops)
            for (int i=1; i<=N; ++i)
                {
                auto key = std::make_pair(opname,i);
                if (cache.count(key)) continue;
                auto opT = sites_.op(opname,i);
                ITensor U,D;
                diagHermitian(opT,U,D);
                cache[key] = MettsEigBasis{U,uniqueIndex(U,opT)};
                }
        return cache;
        }

    // <phi|A|phi> of many operators from one sweep over phi, the port of
    // pyitensor/metts.py's LocalSweep. The served operators are sums of
    // terms on at most two sites, and their values are read off the
    // transfer environments of phi, with no MPO. A key is the one-site
    // operators of a term by ascending site, each one its names in written
    // order, so in the map the pairs of one left operator follow each other
    // by ascending right site. Dense sites only, as METTS.
    using MettsSiteOp = std::pair<int,std::vector<std::string>>;
    using MettsKey = std::vector<MettsSiteOp>;
    struct MettsLocalSweep
        {
        std::vector<bool> served;
        std::vector<std::vector<std::pair<int,Cplx>>> weights; // value, coefficient
        std::map<MettsKey,int> values;
        std::map<MettsSiteOp,std::vector<ITensor>> tensors; // in the order they act
        };

    // The sweep of the operators of terms_ops it can measure: it serves
    // none when one MPO each folds fewer site tensors, N per operator
    // (local_sweep() there). A fermionic name (it starts with C) keeps the
    // MPO, whose builder threads the string.
    MettsLocalSweep
    metts_local_sweep(std::vector<std::vector<MOTerm>> const& terms_ops) const
        {
        int N = sites_.length();
        MettsLocalSweep sw;
        sw.served.assign(terms_ops.size(),false);
        sw.weights.resize(terms_ops.size());
        long nserved = 0;
        for (size_t k=0; k<terms_ops.size(); ++k)
            {
            std::vector<std::pair<MettsKey,Cplx>> found;
            bool local = true;
            for (auto const& t : terms_ops[k])
                {
                std::map<int,std::vector<std::string>> by_site;
                for (auto const& f : t.factors)
                    {
                    if (f.name.empty() || f.name[0]=='C' || f.site<1 || f.site>N)
                        local = false;
                    else if (f.name!="Id") by_site[f.site].push_back(f.name);
                    }
                if (by_site.size()>2) local = false;
                if (!local) break;
                MettsKey key;
                for (auto const& s : by_site)
                    key.push_back(MettsSiteOp(s.first,s.second));
                found.push_back(std::make_pair(key,t.coef));
                }
            if (!local) continue;
            sw.served[k] = true;
            ++nserved;
            for (auto const& f : found)
                {
                int next = (int)sw.values.size();
                int v = sw.values.insert(std::make_pair(f.first,next)).first->second;
                sw.weights[k].push_back(std::make_pair(v,f.second));
                }
            }
        std::map<MettsSiteOp,int> last; // the last right site of each left one
        for (auto const& kv : sw.values)
            {
            for (auto const& o : kv.first) sw.tensors[o];
            if (kv.first.size()==2) last[kv.first[0]] = kv.first[1].first;
            }
        long folds = 2L*N+(long)sw.tensors.size();
        for (auto const& l : last) folds += l.second-l.first.first;
        if (nserved<2 || folds>N*nserved)
            {
            sw.served.assign(terms_ops.size(),false);
            sw.values.clear();
            sw.tensors.clear();
            return sw;
            }
        for (auto& o : sw.tensors)
            {
            auto const& names = o.first.second;
            for (int j=(int)names.size()-1; j>=0; --j)
                o.second.push_back(op(sites_,names[j],o.first.first));
            }
        return sw;
        }

    std::vector<Cplx>
    metts_measure_local(MettsLocalSweep const& sw, MPS const& phi) const
        {
        std::vector<Cplx> out(sw.served.size(),Cplx(0.0,0.0));
        if (sw.values.empty()) return out;
        int N = length(phi);
        // bras with their links primed; the site index stays shared
        std::vector<ITensor> bra(N+1);
        for (int i=1; i<=N; ++i)
            {
            bra[i] = dag(phi(i));
            if (i>1) bra[i] = prime(bra[i],commonIndex(phi(i-1),phi(i)));
            if (i<N) bra[i] = prime(bra[i],commonIndex(phi(i),phi(i+1)));
            }
        // Fold site i into an environment on either side (an empty one is
        // the edge of the chain), with the operators of `on` on the ket.
        auto fold = [&](ITensor const& E, int i,
                        std::vector<ITensor> const* on) -> ITensor
            {
            ITensor T = phi(i);
            if (on)
                for (auto const& M : *on)
                    {
                    T = T*M;
                    T.noPrime(TagSet("Site"));
                    }
            if (E) T = E*T;
            return T*bra[i];
            };
        std::vector<ITensor> L(N+2), R(N+2); // L[i]: sites 1..i, R[i]: i..N
        for (int i=1; i<N; ++i) L[i] = fold(L[i-1],i,nullptr);
        for (int i=N; i>=1; --i) R[i] = fold(R[i+1],i,nullptr);
        std::map<MettsSiteOp,ITensor> blocks; // closed on their right
        auto close = [&](ITensor const& E, MettsSiteOp const& o) -> Cplx
            {
            ITensor& B = blocks[o];
            if (!B) B = fold(R[o.first+1],o.first,&sw.tensors.at(o));
            if (!E) return eltC(B);
            return eltC(E*B);
            };
        std::vector<Cplx> values(sw.values.size());
        MettsSiteOp const* left = nullptr;
        ITensor run;
        int at = 0;
        for (auto const& kv : sw.values)
            {
            auto const& key = kv.first;
            if (key.empty()) values[kv.second] = eltC(R[1]);
            else if (key.size()==1)
                values[kv.second] = close(L[key[0].first-1],key[0]);
            else
                {
                if (!left || *left!=key[0])
                    {
                    left = &key[0];
                    at = key[0].first;
                    run = fold(L[at-1],at,&sw.tensors.at(key[0]));
                    }
                while (at+1<key[1].first) { ++at; run = fold(run,at,nullptr); }
                values[kv.second] = close(run,key[1]);
                }
            }
        for (size_t k=0; k<sw.weights.size(); ++k)
            for (auto const& w : sw.weights[k]) out[k] += w.second*values[w.first];
        return out;
        }

    // A random CPS: at each site, uniformly picks one eigenstate of the
    // named single-site Hermitian operator opname (e.g. "Sz") -- a valid
    // seed for the METTS Markov chain regardless of choice (the chain's
    // stationary distribution doesn't depend on the starting CPS, only
    // how many warmup steps are needed to reach it -- White & Stoudenmire,
    // arXiv:1002.1305, Sec. 2).
    MPS
    random_cps(std::string const& opname, std::mt19937_64& rng,
               MettsEigCache const& eigcache) const
        {
        int N = sites_.length();
        std::vector<ITensor> vectors(N);
        for (int i=1; i<=N; ++i)
            {
            auto const& eb = eigcache.at(std::make_pair(opname,i));
            std::uniform_int_distribution<int> dist(1,itensor::dim(eb.eig));
            int k = dist(rng);
            vectors[i-1] = eb.U*setElt(eb.eig(k));
            }
        return build_product_state(vectors);
        }

    // Sequential ("perfect sampling") collapse of MPS wf onto a new CPS
    // built from eigenstates of the single-site Hermitian operator
    // opname -- direct port of pyitensor/metts.py's collapse_to_cps(),
    // see its own docstring for the full derivation; the paper's "quantum
    // measurement" collapse step (Sec. 2.2) generalized from a single
    // qubit measurement to the whole chain via one left-to-right sweep.
    //
    // Canonicalizing to site 1 first (wf.position(1)) makes every site
    // i>1 right-orthonormal; contracting the running "collapsed-so-far"
    // amplitude L into site i's tensor and rotating into the eigenbasis
    // via dag(U) gives `rot`, whose diagonal marginal probabilities
    // (summed over whatever's left of the chain to the right) fall out
    // directly as the diagonal of rot*dag(prime(rot,eig)) -- no explicit
    // partial trace needed, since right-orthonormality already performs
    // it, and (unlike the manual-index-bookkeeping pyitensor port) no
    // special-casing of the last site either: ITensor's own automatic
    // index contraction handles "no right link left" (i==N) the same way
    // as any other site.
    MPS
    collapse_to_cps(MPS wf, std::string const& opname, std::mt19937_64& rng,
                     MettsEigCache const& eigcache) const
        {
        int N = sites_.length();
        wf.position(1);
        std::vector<ITensor> vectors(N);
        ITensor L; // default-constructed/"null" (operator bool()==false) until i>1's first assignment
        for (int i=1; i<=N; ++i)
            {
            auto const& eb = eigcache.at(std::make_pair(opname,i));
            auto const& U = eb.U;
            auto const& eig = eb.eig;
            int dim_i = itensor::dim(eig);

            ITensor T = wf.A(i);
            if (L) T *= L;
            ITensor rot = dag(U)*T;
            ITensor probs = rot*dag(prime(rot,eig));

            std::vector<double> probs_raw(dim_i), p(dim_i);
            double total = 0.0;
            for (int k=1; k<=dim_i; ++k)
                {
                probs_raw[k-1] = probs.eltC(eig(k),prime(eig)(k)).real();
                total += probs_raw[k-1];
                }
            for (int k=0; k<dim_i; ++k) p[k] = probs_raw[k]/total;
            std::discrete_distribution<int> dist(p.begin(),p.end());
            int k = dist(rng)+1; // 1-based

            vectors[i-1] = U*setElt(eig(k));
            if (i<N)
                {
                ITensor Lnew = rot*setElt(eig(k));
                L = Lnew*(1.0/std::sqrt(probs_raw[k-1]));
                }
            }
        return build_product_state(vectors);
        }

    // Thin wrappers around v3's applyMPO() that always restore the result's
    // physical index to the standard, unprimed convention. Plain applyMPO()
    // doesn't do this itself: it contracts K against whichever leg of K
    // actually matches x's own physical index, so if x already carries a
    // primed physical leg (e.g. the result of an *earlier* unwrapped
    // MPO application), the *new* result comes out the other way round
    // (unprimed in this case, but in general whatever K's other leg is) --
    // numerically consistent for a single use, but silently breaks the very
    // next sum()/mult of two such results against each other (sum() and
    // operator+= require literally matching index structure). Confirmed
    // directly: cvm_dynamical_correlator()'s S2|wf0_> came back with a
    // primed physical leg while apply_mpo(A,x=that state)'s came back
    // unprimed, and bicstab()'s very first "sum(b,-1*apply_mpo(A,x))"
    // aborted with "different index structure". Every applyMPO() call in
    // this class goes through here instead so that invariant -- "every MPS
    // this class hands back or feeds into sum()/bicstab() has an unprimed
    // physical index" -- always holds, not just in the call sites that
    // happened to get exercised so far.
    //
    // TagSet("Site") re-parses its string argument every call (same cost
    // already profiled and fixed for TagSet("a") in arnoldi_smallest_real
    // below -- see that function's own comment); apply_mpo() is the
    // single most-invoked helper in this file (every MPO application:
    // KPM's Chebyshev recursion, time evolution, the generalized-
    // eigenproblem solver, bicstab/CVM, custom_exp/evoloperator, ...), so
    // a function-local static avoids re-parsing it on every one of those
    // calls instead of just the iDMRG-specific functions the earlier pass
    // covered.
    MPS
    apply_mpo(MPO const& K, MPS const& x, Args const& args) const
        {
        if (state_sketch_from(maxLinkDim(K),SKETCH_APPLY_BOND))
            {
            std::mt19937_64 own(0);
            return compress_states({{1.0,&K,&x}},args.getInt("MaxDim",maxm_),
                                        args.getReal("Cutoff",cutoff_),sketch_rng(own));
            }
        return density_apply_mpo(K,x,args);
        }

    // apply_mpo without the sketch: the KPM recursion with the energy
    // truncation keeps the density matrices, as "python" does
    MPS
    density_apply_mpo(MPO const& K, MPS const& x, Args const& args) const
        {
        static const TagSet site_tag("Site");
        auto out = applyMPO(K,x,args);
        out.noPrime(site_tag);
        return out;
        }

    MPS
    apply_mpo(MPO const& K, MPS const& x, MPS const& x0, Args const& args) const
        {
        static const TagSet site_tag("Site");
        auto out = applyMPO(K,x,x0,args);
        out.noPrime(site_tag);
        return out;
        }

    // K x with nothing truncated: the site tensors contracted one by one
    // and the two links of each bond combined into one of dimension
    // D_K D_x. ITensor v3's applyMPO takes "DensityMatrix" or "Fit" only,
    // and both truncate. The physical index comes back unprimed, as from
    // apply_mpo(). No gauge is assumed. Dense indices only (the callers
    // reject a sector).
    MPS
    exact_apply_mpo(MPO const& K, MPS const& x) const
        {
        static const TagSet site_tag("Site");
        int N = length(x);
        if (length(K)!=N)
            throw std::invalid_argument("Chain::exact_apply_mpo: the MPO and the MPS have different lengths");
        std::vector<ITensor> T(N+1);
        for (int j=1;j<=N;j++) T[j] = K(j)*x(j);
        for (int j=1;j<N;j++)
            {
            auto C = std::get<0>(combiner(IndexSet(linkIndex(K,j),linkIndex(x,j)),
                                          Args("Tags",tinyformat::format("Link,l=%d",j))));
            T[j] *= C;
            T[j+1] *= dag(C);
            }
        MPS out(N);
        for (int j=1;j<=N;j++) out.set(j,T[j]);
        out.noPrime(site_tag);
        out.leftLim(0);
        out.rightLim(N+1);
        return out;
        }

    // sum_k terms[k] as one direct sum, right-canonical with its centre on
    // site 1 and nothing truncated (cbe.h's direct_sum_right_canonical).
    // Dense indices only (the callers reject a sector).
    MPS
    exact_sum_right_canonical(std::vector<MPS> const& terms) const
        {
        return cbe::direct_sum_right_canonical<MPS>(terms);
        }

    // Restarted Arnoldi on a matrix-free operator over ITensor "vectors"
    // (the two-site blocks of nhdmrg()): builds a krylovdim-step Krylov
    // space with modified Gram-Schmidt (plus one re-orthogonalization
    // pass), diagonalizes the small Hessenberg matrix once per build with
    // ITensor's dense non-hermitian eigen(), keeps the Ritz pair selected
    // by `sel`, and restarts from that Ritz vector. This is the C++
    // stand-in for the reference's KrylovKit eigsolve(...;
    // ishermitian=false, which=:SR) local solver -- like there, it runs
    // at low accuracy per bond (the outer DMRG sweeps do the actual
    // converging). Remaining restarts are skipped when the standard
    // Arnoldi residual bound ||A y - lambda y|| = |h(m+1,m)|*|last
    // Ritz-vector component| certifies the build already converged --
    // that check reuses the one end-of-build diagonalization, so it is
    // free, and it halves the matvec count on already-converged bonds.
    // A per-step stop-on-stable-Ritz-value exit (the idea pyitensor's
    // hermitian _lanczos_ground_state uses) was tried and reverted:
    // unlike the symmetric tridiagonal solve there, the non-hermitian
    // Hessenberg eigen() per step costs as much as the matvec it hopes
    // to save at these block sizes -- measured directly on a 20-site
    // chain, the per-step variant REGRESSED nhdmrg from ~30s to ~104s.
    // (The vendored ITensor/itensor/iterativesolvers.h has its own
    // arnoldi(), but it only supports LargestMagnitude/SmallestReal
    // selection -- neither the Closest anchoring nor the SRTieBreak
    // below is expressible with it, and those selections are
    // load-bearing, see the Sel notes.)
    //
    // Ritz-value selection (`sel`):
    //  - SR: smallest real part (the reference's :SR).
    //  - Closest: closest to `target`. nhdmrg() uses this for the adjoint
    //    (left-eigenvector) solve, with target=conj(lambda_right): the
    //    reference selects :SR independently on both sides, but when
    //    several eigenvalues share the smallest real part (e.g. a complex-
    //    conjugate pair of a PT-symmetric Hamiltonian, where Re-ordering
    //    cannot distinguish a+bi from a-bi) the two independent solves can
    //    lock onto *different* members of that degenerate set -- and the
    //    left/right vectors of different eigenstates are mutually
    //    biorthogonal, so <thl|thr> collapses to ~0 and the sweep never
    //    converges (confirmed directly on a staggered-imaginary-field XX
    //    chain). Anchoring the left solve to the right solve's eigenvalue
    //    pins both onto the same eigenpair.
    //  - SRTieBreak: smallest real part, but among Ritz values whose real
    //    parts sit within a small tolerance of the *global* minimum, the
    //    one closest to `target` (the previous bond's eigenvalue). Used
    //    by the right solve from the second bond on, so a Re-degenerate
    //    +-Im pair cannot make consecutive bond solves flip branch
    //    mid-sweep (the same failure mode as above, one level up: each
    //    flip re-targets the truncation onto a different eigenstate, and
    //    the sweep stalls at a non-eigenstate -- also confirmed on the
    //    same XX chain). The global-min-then-candidates formulation is
    //    deliberately identical to pyitensor/nhdmrg.py's _select_ritz
    //    (an earlier greedy running-best variant here could settle on a
    //    different member of a degenerate cluster than the Python port,
    //    silently diverging the backends on exactly the spectra the
    //    tie-break exists for).
    enum class Sel { SR, Closest, SRTieBreak };

    // Ritz-value selection given a Krylov-subspace-size-m eigenvalue list;
    // factored out of arnoldi_smallest_real so its early-exit convergence
    // check (see that method's own early_tol comment) can reuse *exactly*
    // the same selection logic as the final post-loop selection, rather
    // than risking the two silently drifting apart. Pure post-processing
    // of an already-computed eigenvalue list, no ITensor calls -- the
    // global-min-then-candidates SRTieBreak formulation is deliberately
    // identical to pyitensor/nhdmrg.py's _select_ritz (an earlier greedy
    // running-best variant here could settle on a different member of a
    // degenerate cluster than the Python port, silently diverging the
    // backends on exactly the spectra the tie-break exists for).
    static int
    arnoldi_select_kbest(std::vector<Cplx> const& ev, Sel sel, Cplx target)
        {
        int m = (int)ev.size();
        int kbest = 1;
        if (sel==Sel::Closest)
            {
            for (int k=2;k<=m;++k)
                if (std::abs(ev[k-1]-target)<std::abs(ev[kbest-1]-target))
                    kbest = k;
            }
        else
            {
            double remin = ev[0].real();
            for (int k=2;k<=m;++k) remin = std::min(remin,ev[k-1].real());
            if (sel==Sel::SRTieBreak)
                {
                // The tie window is measured against the Ritz spectrum's
                // own spread, which is free of the units and of any
                // constant offset, plus a roundoff floor that keeps a
                // genuinely Re-degenerate pair (split only by roundoff of
                // order eps*|E|) inside it. It used to be
                // 1e-6*(1+|remin|): absolute below unit scale and growing
                // with an offset, so once it exceeded the real-part gap the
                // sweep followed the previous bond onto a converged EXCITED
                // eigenpair -- 0.449 to 1.85 off below s=2.2e-6 on a 6-site
                // chain, and likewise above an offset of about gap/1e-6
                // (2026-09-25b audit, finding 25). Identical to
                // pyitensor/nhdmrg.py's _select_ritz. <=, so a lone or an
                // all-equal set of Ritz values stays a candidate.
                double remax = remin, amax = 0.0;
                for (int k=1;k<=m;++k)
                    {
                    remax = std::max(remax,ev[k-1].real());
                    amax = std::max(amax,std::abs(ev[k-1]));
                    }
                double degtol = 1e-6*(remax-remin)
                              + 100.0*std::numeric_limits<double>::epsilon()*amax;
                kbest = 0;
                for (int k=1;k<=m;++k)
                    if (ev[k-1].real()<=remin+degtol)
                        if (kbest==0 ||
                            std::abs(ev[k-1]-target)<std::abs(ev[kbest-1]-target))
                            kbest = k;
                }
            else
                {
                for (int k=2;k<=m;++k)
                    if (ev[k-1].real()<ev[kbest-1].real()) kbest = k;
                }
            }
        return kbest;
        }

    // early_tol<0 (default): disabled, matching this method's original
    // behavior exactly -- every pre-existing caller (nhdmrg_one_sweep's
    // two calls above) always builds the *full* krylovdim-size Krylov
    // subspace before checking convergence, same as before this parameter
    // existed. early_tol>=0 (idmrg_local_solve's own call, below) checks
    // the *same* Arnoldi residual bound this method's between-restart
    // check already trusts to declare "good enough, skip further
    // restarts" -- but after every Krylov-vector addition instead of only
    // once the full krylovdim has been built, so a local solve that's
    // already converged (the common case away from a near-degenerate
    // spectrum) stops paying for further matvecs it doesn't need. This
    // isn't new solver math: the "happy breakdown" branch just above
    // already proves an early-terminated (m<krylovdim) Krylov subspace is
    // handled correctly by the existing post-loop selection/build code
    // (whatever final m is, that code already runs on it) -- early_tol
    // just generalizes that same trigger from "residual is exactly zero"
    // to "residual is below tolerance", reusing arnoldi_select_kbest so
    // the *decision* of which Ritz pair is "best" can never disagree
    // between the early check and the eventual real answer.
    template <typename Fn>
    std::pair<Cplx,ITensor>
    arnoldi_smallest_real(Fn&& A, ITensor x0, int krylovdim, int restarts,
                          Sel sel=Sel::SR, Cplx target=0,
                          double early_tol=-1.0) const
        {
        // TagSet("a") parses its string argument every call (confirmed
        // via profiling to be a real, measurable cost: TagSet parsing +
        // its own strtol calls showed up at several percent of total
        // iDMRG runtime) -- a function-local static parses it exactly
        // once and every subsequent call just copies the already-parsed
        // TagSet. idmrg_extend_HL/HR below apply the same fix to their
        // own TagSet("Site").
        static const TagSet a_tag("a");
        Cplx lambda = 0;
        // The operator's own scale, for the three stopping tests below:
        // the largest ||A v|| over every unit vector it has been applied to
        // in this call (the start, then each Krylov vector, whose spread
        // this picks up even when the start is a near-eigenvector of
        // eigenvalue ~0), capped at 1. The tests used to be absolute --
        // breakdown at ||w|| < 1e-13, and the early and restart residual
        // tests at 1e-10*(1+|lambda|) -- so for s*H below unit scale the
        // local solve returned an unconverged vector as converged: the v3
        // iDMRG density was 1e-5..1e-3 relative off at s=1e-11..1e-12 and
        // O(1) off with the wrong sign from 1e-13 down, all with
        // converged=True (2026-09-25b audit, finding 27). Capped at 1 so
        // that at an operator scale of 1 or more (every ordinary
        // Hamiltonian) the tests are the unscaled ones, exactly;
        // min(1,||A||)+|lambda| is scale-covariant below that.
        double opnorm = 0.0;
        auto opscale = [&]() { return std::min(1.0,opnorm); };
        for (int r=0;r<restarts;++r)
            {
            double nx = norm(x0);
            if (nx<1e-14) break; // degenerate start, keep whatever we have
            x0 /= nx;
            std::vector<ITensor> V;
            V.push_back(x0);
            std::vector<std::vector<Cplx>> h(krylovdim+1,
                    std::vector<Cplx>(krylovdim,Cplx(0,0)));
            int m = 0;
            for (int j=0;j<krylovdim;++j)
                {
                auto w = A(V.at(j));
                opnorm = std::max(opnorm,norm(w));
                for (int i=0;i<=j;++i)
                    {
                    auto c = eltC(dag(V.at(i))*w);
                    h.at(i).at(j) = c;
                    w -= c*V.at(i);
                    }
                for (int i=0;i<=j;++i)
                    {
                    auto c = eltC(dag(V.at(i))*w);
                    h.at(i).at(j) += c;
                    w -= c*V.at(i);
                    }
                m = j+1;
                double nw = norm(w);
                h.at(j+1).at(j) = nw;
                // happy breakdown: invariant subspace (relative to the
                // operator's scale, see opnorm; ! > so that w = 0, the
                // start in the kernel of a zero operator, breaks too)
                if (!(nw > 1e-13*opscale())) break;
                // Early-exit convergence check (see early_tol's own
                // comment above). Skipped below m=8 (a residual bound
                // from a tiny subspace is not a reliable signal) and only
                // run every 3rd iteration above that: measured directly
                // (S=1/2 Heisenberg iDMRG) that most local solves in the
                // later, expensive macro-iterations (largest bond
                // dimension) do NOT converge before the full krylovdim,
                // so checking every single iteration mostly just pays for
                // an extra small eigen() + Index/TagSet construction with
                // no payoff in the cases that dominate wall time --
                // checking less often keeps that wasted cost small while
                // still catching genuine early convergence (common in the
                // cheap, small-bond-dimension early macro-iterations)
                // within at most 2 extra Krylov vectors of when it
                // actually happens. Always skipped when early_tol<0
                // (every pre-existing caller), so this adds zero cost to
                // nhdmrg_one_sweep's own two arnoldi_smallest_real calls.
                if (early_tol>=0 && m>=8 && m%3==0)
                    {
                    auto a_chk = Index(m,a_tag);
                    auto Hm_chk = ITensor(prime(a_chk),a_chk);
                    for (int ii=0;ii<m;++ii)
                    for (int jj=0;jj<m;++jj)
                        if (ii<=jj+1) Hm_chk.set(prime(a_chk)(ii+1),a_chk(jj+1),h.at(ii).at(jj));
                    ITensor Wchk,Dchk;
                    eigen(Hm_chk,Wchk,Dchk);
                    auto cchk = commonIndex(Wchk,Dchk);
                    std::vector<Cplx> ev_chk(m);
                    for (int k=1;k<=m;++k) ev_chk[k-1] = eltC(Dchk,cchk(k),prime(cchk)(k));
                    int kbest_chk = arnoldi_select_kbest(ev_chk,sel,target);
                    Cplx ebest_chk = ev_chk[kbest_chk-1];
                    double resid_chk = nw*std::abs(eltC(Wchk,a_chk(m),cchk(kbest_chk)));
                    if (resid_chk<=early_tol*(opscale()+std::abs(ebest_chk))) break;
                    }
                if (j+1<krylovdim) V.push_back(w/nw);
                }
            auto a = Index(m,a_tag);
            auto Hm = ITensor(prime(a),a);
            for (int i=0;i<m;++i)
            for (int j=0;j<m;++j)
                if (i<=j+1) Hm.set(prime(a)(i+1),a(j+1),h.at(i).at(j));
            ITensor W,D;
            eigen(Hm,W,D);
            auto c = commonIndex(W,D);
            std::vector<Cplx> ev(m);
            for (int k=1;k<=m;++k) ev[k-1] = eltC(D,c(k),prime(c)(k));
            int kbest = arnoldi_select_kbest(ev,sel,target);
            Cplx ebest = ev[kbest-1];
            ITensor xnew;
            for (int i=0;i<m;++i)
                {
                auto coef = eltC(W,a(i+1),c(kbest));
                if (!xnew) xnew = coef*V.at(i);
                else xnew += coef*V.at(i);
                }
            lambda = ebest;
            x0 = xnew;
            // standard Arnoldi residual bound for the selected Ritz pair:
            // ||A y - lambda y|| = |h(m+1,m)| * |last component of the
            // Hessenberg eigenvector|; when the build already converged,
            // further restarts would just rebuild the same subspace
            double resid_est = h.at(m).at(m-1).real()
                              *std::abs(eltC(W,a(m),c(kbest)));
            if (resid_est <= 1e-10*(opscale()+std::abs(ebest))) break;
            }
        return {lambda,x0};
        }

    // Every Ritz index (0-based), most wanted first under `sel`; the first
    // entry is arnoldi_select_kbest's choice exactly (stable sorts, so a
    // tie goes to the lowest index, as that function's strict < does).
    // SR sorts by real part, Closest by the distance to `target`, and
    // SRTieBreak puts arnoldi_select_kbest's candidate set first, sorted by
    // the distance to `target`, and the rest after it by real part. The
    // same rule as pyitensor/nhdmrg.py's _ritz_order; nh_krylov_schur keeps
    // a leading slice of it at every thick restart.
    static std::vector<int>
    nh_ritz_order(std::vector<Cplx> const& ev, Sel sel, Cplx target)
        {
        int m = (int)ev.size();
        std::vector<int> idx(m);
        for (int k=0;k<m;++k) idx[k] = k;
        auto by_dist = [&](int a, int b)
            { return std::abs(ev[a]-target)<std::abs(ev[b]-target); };
        auto by_re = [&](int a, int b) { return ev[a].real()<ev[b].real(); };
        if (sel==Sel::Closest)
            {
            std::stable_sort(idx.begin(),idx.end(),by_dist);
            return idx;
            }
        if (sel==Sel::SRTieBreak)
            {
            // the tie window of arnoldi_select_kbest, spelled the same way
            double remin = ev[0].real();
            for (int k=1;k<m;++k) remin = std::min(remin,ev[k].real());
            double remax = remin, amax = 0.0;
            for (int k=0;k<m;++k)
                {
                remax = std::max(remax,ev[k].real());
                amax = std::max(amax,std::abs(ev[k]));
                }
            double degtol = 1e-6*(remax-remin)
                          + 100.0*std::numeric_limits<double>::epsilon()*amax;
            std::vector<int> cand, rest;
            for (int k=0;k<m;++k)
                {
                if (ev[k].real()<=remin+degtol) cand.push_back(k);
                else rest.push_back(k);
                }
            std::stable_sort(cand.begin(),cand.end(),by_dist);
            std::stable_sort(rest.begin(),rest.end(),by_re);
            cand.insert(cand.end(),rest.begin(),rest.end());
            return cand;
            }
        std::stable_sort(idx.begin(),idx.end(),by_re);
        return idx;
        }

    // Krylov-Schur (thick-restart) Arnoldi for the NH-DMRG sweep, a port of
    // pyitensor/nhdmrg.py's _krylov_schur_smallest_real (see its docstring
    // for the algorithm and for why it replaced arnoldi_smallest_real's
    // restart on the single selected Ritz vector there): `restarts` thick
    // restarts, so restarts+1 Krylov builds of at most `krylovdim`
    // vectors; between builds the 3/5 most
    // wanted Ritz vectors (nh_ritz_order) are kept, orthonormalized in
    // coefficient space by modified Gram-Schmidt with a reorthogonalization
    // pass (a column left with less than 1e-8 of its norm is dropped, the
    // first is always kept), the leading block becomes Z^dag h Z and the
    // coupling row h(m,m-1) Z(m-1,:) onto the old residual vector, which
    // stays the next Krylov vector. The span of those Ritz vectors is
    // invariant under h, so the Arnoldi relation and the residual bound
    // |h(m,m-1)| |y(m-1)| hold across the restart. Stopping tests and the
    // operator scale opnorm as in arnoldi_smallest_real, which iDMRG keeps
    // using unchanged.
    template <typename Fn>
    std::pair<Cplx,ITensor>
    nh_krylov_schur(Fn&& A, ITensor x0, int krylovdim, int restarts,
                    Sel sel=Sel::SR, Cplx target=0) const
        {
        static const TagSet a_tag("a");
        double nx = norm(x0);
        if (nx<1e-14) return {Cplx(0,0),x0};
        x0 /= nx;
        double opnorm = 0.0;
        auto opscale = [&]() { return std::min(1.0,opnorm); };
        int kd = krylovdim;
        std::vector<ITensor> V;
        V.push_back(x0);
        std::vector<std::vector<Cplx>> h(kd+1,std::vector<Cplx>(kd,Cplx(0,0)));
        int k = 0; // leading vectors carried over by the last thick restart
        Cplx lambda = 0;
        ITensor x = x0;
        int nbuilds = std::max(0,restarts)+1; // restarts thick restarts
        for (int r=0;r<nbuilds;++r)
            {
            int m = kd;
            bool breakdown = false;
            for (int j=k;j<kd;++j)
                {
                auto w = A(V.at(j));
                opnorm = std::max(opnorm,norm(w));
                for (int pass=0;pass<2;++pass)
                for (int i=0;i<=j;++i)
                    {
                    auto c = eltC(dag(V.at(i))*w);
                    h.at(i).at(j) += c;
                    w -= c*V.at(i);
                    }
                double nw = norm(w);
                h.at(j+1).at(j) = nw;
                // happy breakdown: an invariant subspace (relative to the
                // operator's scale; ! > so that w = 0 breaks too)
                if (!(nw > 1e-13*opscale())) { m = j+1; breakdown = true; break; }
                V.push_back(w/nw);
                }
            auto a = Index(m,a_tag);
            auto Hm = ITensor(prime(a),a);
            for (int i=0;i<m;++i)
            for (int j=0;j<m;++j)
                Hm.set(prime(a)(i+1),a(j+1),h.at(i).at(j));
            ITensor W,D;
            eigen(Hm,W,D);
            auto c = commonIndex(W,D);
            std::vector<Cplx> ev(m);
            for (int q=1;q<=m;++q) ev[q-1] = eltC(D,c(q),prime(c)(q));
            auto Y = [&](int i, int q) { return eltC(W,a(i+1),c(q+1)); };
            auto order = nh_ritz_order(ev,sel,target);
            int ib = order[0];
            lambda = ev[ib];
            ITensor xnew;
            for (int i=0;i<m;++i)
                {
                if (!xnew) xnew = Y(i,ib)*V.at(i);
                else xnew += Y(i,ib)*V.at(i);
                }
            x = xnew;
            double resid = std::abs(h.at(m).at(m-1))*std::abs(Y(m-1,ib));
            if (breakdown || r==nbuilds-1
                || resid <= 1e-10*(opscale()+std::abs(lambda))) break;
            // thick restart
            int nkeep = std::max(1,(3*m)/5);
            std::vector<std::vector<Cplx>> Z;
            for (int t=0;t<nkeep;++t)
                {
                std::vector<Cplx> v(m);
                for (int i=0;i<m;++i) v[i] = Y(i,order[t]);
                double nv0 = 0.0;
                for (auto const& z : v) nv0 += std::norm(z);
                nv0 = std::sqrt(nv0);
                for (int pass=0;pass<2;++pass)
                for (auto const& u : Z)
                    {
                    Cplx p = 0;
                    for (int i=0;i<m;++i) p += std::conj(u[i])*v[i];
                    for (int i=0;i<m;++i) v[i] -= p*u[i];
                    }
                double nv = 0.0;
                for (auto const& z : v) nv += std::norm(z);
                nv = std::sqrt(nv);
                if (nv>1e-8*nv0 || Z.empty())
                    {
                    for (auto& z : v) z /= nv;
                    Z.push_back(v);
                    }
                }
            int kn = (int)Z.size();
            std::vector<std::vector<Cplx>> hn(kd+1,std::vector<Cplx>(kd,Cplx(0,0)));
            for (int p=0;p<kn;++p)
            for (int q=0;q<kn;++q)
                {
                Cplx t = 0;
                for (int i=0;i<m;++i)
                for (int j=0;j<m;++j)
                    t += std::conj(Z[p][i])*h.at(i).at(j)*Z[q][j];
                hn.at(p).at(q) = t;
                }
            for (int q=0;q<kn;++q) hn.at(kn).at(q) = h.at(m).at(m-1)*Z[q][m-1];
            std::vector<ITensor> Vn;
            for (int q=0;q<kn;++q)
                {
                ITensor vq;
                for (int i=0;i<m;++i)
                    {
                    if (!vq) vq = Z[q][i]*V.at(i);
                    else vq += Z[q][i]*V.at(i);
                    }
                Vn.push_back(vq);
                }
            Vn.push_back(V.at(m));
            V = Vn;
            h = hn;
            k = kn;
            }
        return {lambda,x};
        }

    // -- iDMRG private helpers (Chain::idmrg_ground_state, public, above) --
    // A direct C++ translation of pyitensor/idmrg.py's _term_site_matrices/
    // _classify_terms/_active_channels_at/_onsite_matrix/_build_automaton --
    // see that module's own docstrings for the algorithm; comments here
    // only note where the C++ port genuinely differs (dense-array-only
    // automaton storage, 1-based sites, no fermionic support yet).

    // Dense (row-major, (in,out)-convention) matrix for a named single-site
    // operator at 0-based sublattice position p0based -- the C++ analogue
    // of pyitensor's SiteType.matrix(name), read directly off
    // SiteSet::op() (unprimed leg "In", primed leg "Out", same convention
    // _term_site_matrices's own docstring cross-references).
    std::vector<Cplx>
    idmrg_op_dense(int p0based, std::string const& name) const
        {
        int site1 = p0based+1;
        int d = dim(sites_.si(site1));
        auto Op = sites_.op(name,site1);
        auto s = sites_.si(site1);
        auto sp = prime(s);
        std::vector<Cplx> M(d*d,Cplx(0,0));
        for (int i=1;i<=d;++i)
        for (int j=1;j<=d;++j)
            M[(i-1)*d+(j-1)] = eltC(Op,s(i),sp(j));
        return M;
        }

    static std::vector<Cplx>
    idmrg_matmul(std::vector<Cplx> const& A, std::vector<Cplx> const& B, int d)
        {
        std::vector<Cplx> C(d*d,Cplx(0,0));
        for (int i=0;i<d;++i)
        for (int j=0;j<d;++j)
            {
            Cplx acc(0,0);
            for (int k=0;k<d;++k) acc += A[i*d+k]*B[k*d+j];
            C[i*d+j] = acc;
            }
        return C;
        }

    // Name-based fermion classification, mirroring ITensor's own
    // isFermionic() (ITensor/itensor/mps/autompo.cc) and pyitensor's
    // sites/base.py::is_fermionic: any operator name starting with 'C' is
    // fermionic for Jordan-Wigner purposes, on every site type.
    static bool
    idmrg_is_fermionic(std::string const& name)
        { return !name.empty() && name[0]=='C'; }

    // Classifies every term (terms_intra ++ terms_inter, MOTerm's own
    // 1-based sites converted to 0-based here to match idmrg.py's own
    // arithmetic exactly) into 1-site (onsite) and multi-site (bonds) pieces,
    // composing multiple same-site operator factors via reversed matrix
    // product exactly like _term_site_matrices does (mats[-1] first,
    // then left-multiplied by each earlier factor in reverse -- i.e. for
    // factors written [A,B,C] at one site, the composed matrix is C@B@A).
    //
    // The terms arrive *without* any Jordan-Wigner transform applied
    // (infinitechain.py passes to_terms(jordan_wigner_transform=False) --
    // the finite-chain transform's strings run from site 1 of the chain,
    // which an infinite chain does not have). This function threads the
    // string itself, locally and translation-invariantly, exactly like
    // pyitensor/idmrg.py's _term_site_matrices:
    //   * fermionic reordering sign when sorting factors into site order
    //     (by_site below does that sorting, so the sign has to be supplied
    //     here -- autompo.cc's HTerm::add() applies the same sign while
    //     insertion-sorting its own factors);
    //   * an endpoint F factor on any touched site whose own parity differs
    //     from the parity carried in from its left (HTerm::resolve()'s own
    //     need_F);
    //   * F rather than Id in mats_mid on the sites between two touched
    //     ones while the string is open, which idmrg_build_row propagates
    //     along the pending channel spanning the term's two endpoints;
    //   * rejection of odd total fermion parity, whose string could never
    //     be closed within the unit cell.
    // See _term_site_matrices' own (much longer) docstring for the
    // derivation of each of these and for what silently breaks without
    // them (in particular F@C == -C flips the sign of a C-leading hopping
    // term, i.e. a silently non-Hermitian Hamiltonian).
    void
    idmrg_classify_terms(std::vector<MOTerm> const& terms_intra,
                          std::vector<MOTerm> const& terms_inter, int n_uc,
                          std::vector<IdmrgOnsite>& onsite,
                          std::vector<IdmrgBond>& bonds) const
        {
        std::vector<MOTerm> all_terms = terms_intra;
        all_terms.insert(all_terms.end(),terms_inter.begin(),terms_inter.end());
        for (auto const& term : all_terms)
            {
            Cplx coef = term.coef;
            // Sorting the factors into site order is a *fermionic*
            // reordering: every pair of fermionic factors swapped past each
            // other contributes a -1.
            for (size_t x=0;x<term.factors.size();++x)
            for (size_t y=x+1;y<term.factors.size();++y)
                if (term.factors[x].site > term.factors[y].site
                        && idmrg_is_fermionic(term.factors[x].name)
                        && idmrg_is_fermionic(term.factors[y].name))
                    coef = -coef;
            std::map<int,std::vector<std::string>> by_site;
            for (auto const& f : term.factors) by_site[f.site-1].push_back(f.name);
            std::vector<int> rel_sites;
            for (auto const& kv : by_site) rel_sites.push_back(kv.first);
            std::sort(rel_sites.begin(),rel_sites.end());
            std::vector<std::vector<Cplx>> mats;
            std::vector<bool> ferm;
            bool carry = false; // parity carried in from the touched sites to the left
            for (int rel : rel_sites)
                {
                int p = ((rel % n_uc)+n_uc) % n_uc;
                auto const& names = by_site[rel];
                int d = dim(sites_.si(p+1));
                auto combined = idmrg_op_dense(p,names.back());
                for (int k=(int)names.size()-2;k>=0;--k)
                    combined = idmrg_matmul(combined,idmrg_op_dense(p,names[k]),d);
                int nferm = 0;
                for (auto const& nm : names) if (idmrg_is_fermionic(nm)) ++nferm;
                bool site_ferm = (nferm%2)==1;
                if (carry != site_ferm)
                    combined = idmrg_matmul(idmrg_op_dense(p,"F"),combined,d);
                carry = (carry != site_ferm);
                mats.push_back(std::move(combined));
                ferm.push_back(site_ferm);
                }
            if (carry)
                throw std::invalid_argument("Chain::idmrg_ground_state: a term has odd total "
                      "fermion parity -- its Jordan-Wigner string cannot be "
                      "closed within the unit cell");
            if (rel_sites.size()==1)
                onsite.push_back(IdmrgOnsite{rel_sites[0],coef,mats[0]});
            else if (rel_sites.size()>=2)
                {
                int a = rel_sites.front(), b = rel_sites.back();
                if (a>=n_uc)
                    throw std::runtime_error("Chain::idmrg_ground_state: internal error -- "
                          "inter-cell term does not touch the central cell");
                std::vector<std::vector<Cplx>> mid;
                bool open_string = ferm[0];
                size_t next = 1; // the next touched site
                for (int rel=a+1;rel<b;++rel)
                    {
                    int p = rel % n_uc;
                    if (rel==rel_sites[next])
                        {
                        mid.push_back(mats[next]);
                        if (ferm[next]) open_string = !open_string;
                        ++next;
                        continue;
                        }
                    if (open_string) { mid.push_back(idmrg_op_dense(p,"F")); continue; }
                    int d = dim(sites_.si(p+1));
                    std::vector<Cplx> I((size_t)d*d,Cplx(0,0));
                    for (int i=0;i<d;++i) I[(size_t)i*d+i] = Cplx(1,0);
                    mid.push_back(std::move(I));
                    }
                bonds.push_back(IdmrgBond{a,b,mats.front(),mats.back(),std::move(mid),coef});
                }
            }
        }

    // [(bond_index,r), ...] for every multi-site term with a "pending"
    // instance active just before absorbing sublattice p -- exactly
    // idmrg.py's own _active_channels_at, same formula/derivation (see
    // that function's own docstring for why "+1").
    std::vector<std::pair<int,int>>
    idmrg_active_channels_at(std::vector<IdmrgBond> const& bonds, int n_uc, int p) const
        {
        std::vector<std::pair<int,int>> out;
        for (int bi=0;bi<(int)bonds.size();++bi)
            {
            int reach = bonds[bi].rel_b - bonds[bi].rel_a;
            for (int r=1;r<=reach;++r)
                {
                int m = ((bonds[bi].rel_b - r + 1) % n_uc + n_uc) % n_uc;
                if (m==p) out.push_back({bi,r});
                }
            }
        return out;
        }

    std::vector<IdmrgChan>
    idmrg_channels_at(std::vector<IdmrgBond> const& bonds, int n_uc, int p) const
        {
        std::vector<IdmrgChan> chans;
        chans.push_back(IdmrgChan{0,-1,-1}); // S
        chans.push_back(IdmrgChan{1,-1,-1}); // F
        for (auto const& br : idmrg_active_channels_at(bonds,n_uc,p))
            chans.push_back(IdmrgChan{2,br.first,br.second});
        return chans;
        }

    // Sum of coef*mat over every onsite term attributed to sublattice p --
    // an empty vector (not a zero matrix) means "no onsite term here",
    // exactly like idmrg.py's own _onsite_matrix returning None.
    std::vector<Cplx>
    idmrg_onsite_matrix(std::vector<IdmrgOnsite> const& onsite, int p, int d) const
        {
        std::vector<Cplx> mat;
        for (auto const& o : onsite)
            {
            if (o.rel != p) continue;
            if (mat.empty())
                {
                mat.resize(d*d);
                for (int k=0;k<d*d;++k) mat[k] = o.coef*o.mat[k];
                }
            else
                for (int k=0;k<d*d;++k) mat[k] += o.coef*o.mat[k];
            }
        return mat;
        }

    // The dense transition-matrix content for sublattice p, given its own
    // left/right channel lists -- a direct translation of
    // _build_automaton's own big if/elif transition-rule chain (see that
    // function's docstring for the derivation of each case), including its
    // last branch (a pending channel absorbing one more site), which takes
    // the matrix of that site from the bond's own mats_mid.
    IdmrgAutomatonRow
    idmrg_build_row(int p, int n_uc, std::vector<IdmrgBond> const& bonds,
                     std::vector<IdmrgOnsite> const& onsite,
                     std::vector<IdmrgChan> const& left,
                     std::vector<IdmrgChan> const& right) const
        {
        int d = dim(sites_.si(p+1));
        auto onsite_mat = idmrg_onsite_matrix(onsite,p,d);
        IdmrgAutomatonRow row;
        row.p=p; row.d=d; row.left_n=(int)left.size(); row.right_n=(int)right.size();
        row.flat.assign((size_t)row.left_n*row.right_n*d*d,Cplx(0,0));
        auto setmat = [&](int li,int ri,std::vector<Cplx> const& mat)
            {
            size_t base = ((size_t)li*row.right_n+ri)*d*d;
            for (int k=0;k<d*d;++k) row.flat[base+k] = mat[k];
            };
        auto eye = [&]()
            {
            std::vector<Cplx> I(d*d,Cplx(0,0));
            for (int i=0;i<d;++i) I[i*d+i] = Cplx(1,0);
            return I;
            };
        for (int li=0;li<row.left_n;++li)
        for (int ri=0;ri<row.right_n;++ri)
            {
            auto const& lch = left[li];
            auto const& rch = right[ri];
            bool l_triv = (lch.kind==0 || lch.kind==1);
            bool r_triv = (rch.kind==0 || rch.kind==1);
            if (lch.kind==0 && rch.kind==0)
                {
                setmat(li,ri,eye());
                }
            else if (lch.kind==1 && rch.kind==1)
                {
                setmat(li,ri,eye());
                }
            else if (lch.kind==0 && rch.kind==1)
                {
                // This site's own onsite term: starts and completes in one
                // step, direct from S into the accumulator F -- NOT added
                // onto F,F's own self-loop. This is a real, confirmed drift
                // bug fix (found auditing this port against the current
                // pyitensor/idmrg.py, whose own _build_periodic_mpo
                // docstring documents finding and fixing exactly this
                // mistake: "an earlier, wrong version of this function did
                // exactly that -- mat = Id; if onsite_mat is not None: mat
                // += onsite_mat on the F,F entry", which silently drops
                // every onsite term for a chain with no bond terms at all
                // (W stays block-diagonal between {S} and {F,pending...},
                // so <S|W^N|F> is identically 0 for every N), and produces
                // an exponential-in-iteration blow-up once at least one
                // bond term does activate F (each further absorbed site
                // re-adds the onsite content into an already-summed F
                // channel instead of summing it in exactly once) -- see
                // that docstring's own two confirmed reproducers. Putting
                // it here (S,F) instead is the standard upper-triangular-
                // in-channel-index automaton-MPO construction for summing
                // an onsite term into a running total exactly once per site.
                if (!onsite_mat.empty()) setmat(li,ri,onsite_mat);
                }
            else if (lch.kind==0 && !r_triv)
                {
                auto const& b = bonds[rch.bond_index];
                if (rch.r==b.rel_b-b.rel_a && b.rel_a==p)
                    {
                    std::vector<Cplx> mat(d*d);
                    for (int k=0;k<d*d;++k) mat[k] = b.coef*b.mat_a[k];
                    setmat(li,ri,mat);
                    }
                }
            else if (rch.kind==1 && !l_triv)
                {
                auto const& b = bonds[lch.bond_index];
                if (lch.r==1) setmat(li,ri,b.mat_b);
                }
            else if (!l_triv && !r_triv)
                {
                if (lch.bond_index==rch.bond_index && rch.r==lch.r-1)
                    {
                    auto const& b = bonds[lch.bond_index];
                    setmat(li,ri,b.mats_mid[b.rel_b-lch.r-b.rel_a]);
                    }
                }
            }
        return row;
        }

    // Fresh ITensor from row's dense data (bulk case: rank 4). left_idx's
    // dim must equal row.left_n, right_idx's row.right_n, phys_in/out's
    // row.d -- the caller is responsible for supplying Index objects of
    // the right dimension (idmrg_ground_state always does, by
    // construction: cross_idx/HL_mpo/HR_mpo are minted or tracked with
    // exactly these dimensions).
    ITensor
    idmrg_make_W(IdmrgAutomatonRow const& row, Index left_idx, Index right_idx,
                 Index phys_in, Index phys_out) const
        {
        ITensor T(left_idx,phys_in,phys_out,right_idx);
        for (int li=0;li<row.left_n;++li)
        for (int ri=0;ri<row.right_n;++ri)
        for (int si=0;si<row.d;++si)
        for (int so=0;so<row.d;++so)
            {
            Cplx v = row.flat[((size_t)li*row.right_n+ri)*row.d*row.d + si*row.d+so];
            if (v != Cplx(0,0))
                T.set({left_idx(li+1),phys_in(si+1),phys_out(so+1),right_idx(ri+1)},v);
            }
        return T;
        }

    // Boundary tensor for the very first-ever micro-step's left side:
    // row's "S" row only (li=0) -- the C++ analogue of idmrg.py's
    // _project_channel(W_bulk[0],"left",0), but built directly from dense
    // data instead of projecting an existing persistent ITensor (this
    // port never builds one, see idmrg_ground_state's own top comment).
    ITensor
    idmrg_make_W_start(IdmrgAutomatonRow const& row, Index right_idx,
                        Index phys_in, Index phys_out) const
        {
        ITensor T(phys_in,phys_out,right_idx);
        int li = 0; // S
        for (int ri=0;ri<row.right_n;++ri)
        for (int si=0;si<row.d;++si)
        for (int so=0;so<row.d;++so)
            {
            Cplx v = row.flat[((size_t)li*row.right_n+ri)*row.d*row.d + si*row.d+so];
            if (v != Cplx(0,0))
                T.set({phys_in(si+1),phys_out(so+1),right_idx(ri+1)},v);
            }
        return T;
        }

    // Boundary tensor for the very first-ever micro-step's right side:
    // row's "F" column only (ri=1) -- analogue of
    // _project_channel(W_bulk[n_uc-1],"right",1).
    ITensor
    idmrg_make_W_end(IdmrgAutomatonRow const& row, Index left_idx,
                      Index phys_in, Index phys_out) const
        {
        ITensor T(left_idx,phys_in,phys_out);
        int ri = 1; // F
        for (int li=0;li<row.left_n;++li)
        for (int si=0;si<row.d;++si)
        for (int so=0;so<row.d;++so)
            {
            Cplx v = row.flat[((size_t)li*row.right_n+ri)*row.d*row.d + si*row.d+so];
            if (v != Cplx(0,0))
                T.set({left_idx(li+1),phys_in(si+1),phys_out(so+1)},v);
            }
        return T;
        }

    // -- VUMPS / excitation ansatz private helpers (Chain::vumps_ground_state
    // and Chain::vumps_excitation_energies, public, above) --
    //
    // Dense, row-major complex linear algebra throughout (never ITensor
    // tensor-network objects) -- see VumpsResult's own comment for why.
    // Shape conventions (matching pyitensor/vumps.py's and
    // pyitensor/idmrg_excitations.py's own numpy array conventions
    // exactly, so this is a line-for-line port, not a fresh derivation):
    //   AL/AR/AC/B: (D,d_g,D), flattened row-major as (l*d_g+p)*D+r.
    //   C, and every "environment"/"fixed point" (GL,GR,r,l,...): (D,D),
    //   flattened row-major as i*D+j.
    //   A transfer tensor E: (D,D,D,D) axes (l,L,r,R) -- l/r the ket legs,
    //   L/R the bra legs -- flattened row-major as ((l*D+L)*D+r)*D+R.
    //   A grouped automaton W: (Dw,Dw,d_g,d_g) axes (chan_l,chan_r,
    //   phys_in,phys_out), flattened row-major as ((l*Dw+r)*d_g+si)*d_g+so
    //   -- channel 0="S" (start), channel 1="F" (accumulator), channels
    //   2.. "pending" (one per reach-1 bond), same convention
    //   idmrg_channels_at/idmrg_build_row already use.
    // An (D,D,D,D) transfer tensor E, reshaped (D*D,D*D) with row=(l,L),
    // col=(r,R), is exactly the row-major flattening above -- i.e. E
    // itself, reinterpreted with n=D*D, already IS that matrix, needing
    // no data movement (used directly by vx_apply_transfer/
    // vx_dominant_right_fixed_point below).

    static std::vector<Cplx>
    vx_eye(int n)
        {
        std::vector<Cplx> I((size_t)n*n,Cplx(0,0));
        for (int i=0;i<n;++i) I[i*n+i] = Cplx(1,0);
        return I;
        }

    static std::vector<Cplx>
    vx_dagger(std::vector<Cplx> const& A, int m, int n) // A:(m,n) row-major -> (n,m) row-major
        {
        std::vector<Cplx> B((size_t)n*m);
        for (int i=0;i<m;++i)
        for (int j=0;j<n;++j)
            B[j*m+i] = std::conj(A[i*n+j]);
        return B;
        }

    static std::vector<Cplx>
    vx_hermitize(std::vector<Cplx> const& A, int n)
        {
        std::vector<Cplx> H((size_t)n*n);
        for (int i=0;i<n;++i)
        for (int j=0;j<n;++j)
            H[i*n+j] = (A[i*n+j] + std::conj(A[j*n+i]))/2.0;
        return H;
        }

    // op(A) (m,k) times op(B) (k,n), all row-major, op the transpose when
    // ta/tb is set. zgemm is column-major and reads each of these arrays as
    // its transpose, so it is asked for C^T = op(B)^T op(A)^T.
    static std::vector<Cplx>
    vx_gemm(bool ta, bool tb, int m, int n, int k,
            std::vector<Cplx> const& A, std::vector<Cplx> const& B)
        {
        std::vector<Cplx> C((size_t)m*n,Cplx(0,0));
        if (m>0 && n>0 && k>0)
            sketch::gemm<Cplx>(tb,ta,n,m,k,B.data(),A.data(),C.data());
        return C;
        }

    static std::vector<Cplx>
    vx_matmul(std::vector<Cplx> const& A, int am, int ak,
              std::vector<Cplx> const& B, int bk, int bn)
        {
        if (ak!=bk) throw std::runtime_error("Chain::vumps: vx_matmul inner dimension mismatch");
        return vx_gemm(false,false,am,bn,ak,A,B);
        }

    // T4 (D,D,D,D) reinterpreted as an (n,n) matrix (n=D*D, row=(l,L),
    // col=(r,R)) applied to a flat length-n vector -- see this section's
    // own top comment for why no reshaping/data-movement is needed.
    static std::vector<Cplx>
    vx_matvec_row(std::vector<Cplx> const& M, int n, std::vector<Cplx> const& v)
        {
        std::vector<Cplx> y(n,Cplx(0,0));
        for (int i=0;i<n;++i)
            {
            Cplx acc(0,0);
            for (int j=0;j<n;++j) acc += M[i*n+j]*v[j];
            y[i] = acc;
            }
        return y;
        }

    // v^T @ M (v a flat length-n row vector) -- mirror of vx_matvec_row,
    // contracting M's own FIRST (row) index against v instead.
    static std::vector<Cplx>
    vx_vecmat_row(std::vector<Cplx> const& v, std::vector<Cplx> const& M, int n)
        {
        std::vector<Cplx> y(n,Cplx(0,0));
        for (int j=0;j<n;++j)
            {
            Cplx acc(0,0);
            for (int i=0;i<n;++i) acc += v[i]*M[i*n+j];
            y[j] = acc;
            }
        return y;
        }

    // pyitensor idmrg._apply_transfer(E4,rho) = einsum('lLrR,rR->lL',E4,rho)
    // -- E's own row-major (l,L,r,R) flattening is exactly the (D*D,D*D)
    // matrix this contraction needs (row=(l,L), col=(r,R)), so this is a
    // plain matrix-vector product.
    static std::vector<Cplx>
    vx_apply_transfer(std::vector<Cplx> const& E, int D, std::vector<Cplx> const& rho)
        { return vx_matvec_row(E,D*D,rho); }

    // pyitensor idmrg._apply_transfer_from_left(E4,rho) = einsum('lL,lLrR->rR',rho,E4)
    // -- the mirror contraction (rho against E's row index instead of column).
    static std::vector<Cplx>
    vx_apply_transfer_from_left(std::vector<Cplx> const& E, int D, std::vector<Cplx> const& rho)
        { return vx_vecmat_row(rho,E,D*D); }

    // T (D,d_g,D) with operator M (M[i,o] convention: M applied to T's
    // physical leg, M's row=input/T's own physical index, M's col=output)
    // -- pyitensor idmrg_excitations._apply_op_ket's einsum('io,aic->aoc',M,T).
    static std::vector<Cplx>
    vx_apply_op_ket(std::vector<Cplx> const& M, std::vector<Cplx> const& T, int D, int d_g)
        {
        std::vector<Cplx> Y((size_t)D*d_g*D,Cplx(0,0));
        for (int l=0;l<D;++l)
        for (int o=0;o<d_g;++o)
        for (int r=0;r<D;++r)
            {
            Cplx acc(0,0);
            for (int i=0;i<d_g;++i) acc += M[i*d_g+o]*T[(l*d_g+i)*D+r];
            Y[(l*d_g+o)*D+r] = acc;
            }
        return Y;
        }

    // T (D,d_g,D) with its right bond contracted against R (D,D), R's
    // FIRST index matching T's right bond -- pyitensor idmrg_excitations.
    // _cap_right's einsum('aoc,cb->aob',T,R).
    static std::vector<Cplx>
    vx_cap_right(std::vector<Cplx> const& T, int D, int d_g, std::vector<Cplx> const& R)
        {
        return vx_gemm(false,false,D*d_g,D,D,T,R);
        }

    // T's left bond contracted against L (D,D), L's FIRST index matching
    // T's left bond, L's SECOND index becoming the new left index (NOT
    // symmetric with vx_cap_right -- see pyitensor idmrg_excitations.
    // _cap_left's own comment) -- einsum('ba,boc->aoc',L,T).
    static std::vector<Cplx>
    vx_cap_left(std::vector<Cplx> const& L, std::vector<Cplx> const& T, int D, int d_g)
        {
        return vx_gemm(true,false,D,d_g*D,D,L,T);
        }

    // E4[l,L,r,R] for an explicit ket/bra pair (D,d_g,D each, not
    // necessarily the same tensor), with an operator M optionally applied
    // to the ket's physical leg first -- pyitensor idmrg_excitations.
    // _op_transfer_matrix: einsum('lpr,LpR->lLrR', ket', conj(bra)).
    static std::vector<Cplx>
    vx_op_transfer_matrix(std::vector<Cplx> const& ket, int D, int d_g,
                           std::vector<Cplx> const& bra,
                           bool hasM, std::vector<Cplx> const& M)
        {
        std::vector<Cplx> ket2 = hasM ? vx_apply_op_ket(M,ket,D,d_g) : ket;
        std::vector<Cplx> E((size_t)D*D*D*D,Cplx(0,0));
        for (int l=0;l<D;++l)
        for (int Lb=0;Lb<D;++Lb)
        for (int r=0;r<D;++r)
        for (int R=0;R<D;++R)
            {
            Cplx acc(0,0);
            for (int p=0;p<d_g;++p)
                acc += ket2[(l*d_g+p)*D+r]*std::conj(bra[(Lb*d_g+p)*D+R]);
            E[((l*D+Lb)*D+r)*D+R] = acc;
            }
        return E;
        }

    // A (D,D,D,D) tensor of all zeros -- transposed(2,3)->(0,1) NOT needed
    // anywhere; only used as a convenience for "no operator" transfer
    // tensors, kept for symmetry with vx_op_transfer_matrix's own hasM=false
    // path (which never allocates a dummy M at all -- see its own callers).

    // Solve A@x=b (A: n x n row-major, b: length n) via itensor::
    // zgesv_wrapper (column-major internally -- converts on entry, LAPACK
    // solves/overwrites b in place with x).
    static std::vector<Cplx>
    vx_solve(std::vector<Cplx> const& A_row, int n, std::vector<Cplx> b)
        {
        std::vector<Cplx> Acol((size_t)n*n);
        for (int i=0;i<n;++i)
        for (int j=0;j<n;++j)
            Acol[i+j*n] = A_row[i*n+j];
        auto info = zgesv_wrapper(n,1,Acol.data(),b.data());
        if (info!=0)
            throw ITError("Chain::vumps: zgesv_wrapper failed (info="+std::to_string(info)+
                           ") -- the regularized environment linear system is singular "
                           "(a near-critical/gapless transfer spectrum?)");
        return b;
        }

    // LU factorization with partial pivoting of a row-major (n,n) matrix,
    // in place: the factors overwrite A (unit-diagonal L below, U on and
    // above the diagonal) and piv[k] records the row swapped into row k.
    // Together with vx_lu_solve this is scipy's own lu_factor/lu_solve
    // pair, which is what pyitensor idmrg_excitations._channel_resolvent
    // caches per momentum.
    //
    // zgesv_wrapper cannot do this job: it is LAPACK's factor-and-solve in
    // one call and its pivot array is a local of the wrapper (see
    // ITensor's own lapack_wrap.cc), so the factorization cannot be handed
    // back out and reused across right-hand sides, and ITensor exposes no
    // zgetrf/zgetrs wrapper to hold one with. Reusing it matters here
    // because one excitation-ansatz eigensolve asks the SAME map for
    // hundreds of solves -- see vx_resolvent_build.
    static void
    vx_lu_factor(std::vector<Cplx>& A, int n, std::vector<int>& piv)
        {
        piv.assign(n,0);
        for (int k=0;k<n;++k)
            {
            int p = k;
            double best = std::abs(A[(size_t)k*n+k]);
            for (int i=k+1;i<n;++i)
                {
                double v = std::abs(A[(size_t)i*n+k]);
                if (v > best) { best = v; p = i; }
                }
            piv[k] = p;
            if (!(best > 0.0))
                throw ITError("Chain::vumps: vx_lu_factor hit an exactly zero pivot -- "
                               "the regularized environment linear system is singular "
                               "(a near-critical/gapless transfer spectrum?)");
            if (p != k)
                for (int j=0;j<n;++j) std::swap(A[(size_t)k*n+j],A[(size_t)p*n+j]);
            Cplx d = A[(size_t)k*n+k];
            for (int i=k+1;i<n;++i)
                {
                Cplx m = A[(size_t)i*n+k]/d;
                A[(size_t)i*n+k] = m;
                if (m == Cplx(0,0)) continue;
                for (int j=k+1;j<n;++j) A[(size_t)i*n+j] -= m*A[(size_t)k*n+j];
                }
            }
        }

    // A x = b from vx_lu_factor's own output: the row swaps, then forward
    // substitution through the unit-diagonal L, then back substitution
    // through U.
    static std::vector<Cplx>
    vx_lu_solve(std::vector<Cplx> const& LU, std::vector<int> const& piv, int n,
                 std::vector<Cplx> b)
        {
        for (int k=0;k<n;++k)
            {
            int p = piv[k];
            if (p != k) std::swap(b[k],b[p]);
            }
        for (int i=1;i<n;++i)
            {
            Cplx s = b[i];
            for (int j=0;j<i;++j) s -= LU[(size_t)i*n+j]*b[j];
            b[i] = s;
            }
        for (int i=n-1;i>=0;--i)
            {
            Cplx s = b[i];
            for (int j=i+1;j<n;++j) s -= LU[(size_t)i*n+j]*b[j];
            b[i] = s/LU[(size_t)i*n+i];
            }
        return b;
        }

    // Dense (n,n) matrix (n=D*D) representing a linear map action: (D,D)
    // flat -> (D,D) flat, built one standard basis matrix at a time --
    // same style pyitensor's own _dense_linear_map uses.
    static std::vector<Cplx>
    vx_build_linear_map(int D, std::function<std::vector<Cplx>(std::vector<Cplx> const&)> const& action)
        {
        int n = D*D;
        std::vector<Cplx> Mat((size_t)n*n,Cplx(0,0));
        std::vector<Cplx> e(n,Cplx(0,0));
        for (int j=0;j<n;++j)
            {
            e[j] = Cplx(1,0);
            auto col = action(e);
            for (int i=0;i<n;++i) Mat[i*n+j] = col[i];
            e[j] = Cplx(0,0);
            }
        return Mat;
        }

    // trace(conj(A) @ X) = sum_{i,k} conj(A[i,k])*X[k,i] -- NOTE: conj(A)
    // is A's ELEMENTWISE conjugate, not its conjugate transpose (matches
    // numpy's own `A.conj()` used throughout pyitensor/vumps.py and
    // pyitensor/idmrg_excitations.py at exactly these call sites).
    static Cplx
    vx_trace_conjA_X(std::vector<Cplx> const& A, std::vector<Cplx> const& X, int D)
        {
        Cplx s(0,0);
        for (int i=0;i<D;++i)
        for (int k=0;k<D;++k)
            s += std::conj(A[i*D+k])*X[k*D+i];
        return s;
        }

    // sum_i conj(A[i])*B[i] over two equal-length flat arrays, treated as
    // plain vectors regardless of their own logical shape -- C++ analogue
    // of numpy's `np.einsum('...,...->', np.conj(A), B)` reduction used
    // throughout pyitensor/vumps.py's own static-correlator section
    // (`onsite_expectation`/`two_point_correlator`'s norm/val computations).
    static Cplx
    vx_dot_conj(std::vector<Cplx> const& A, std::vector<Cplx> const& B)
        {
        Cplx s(0,0);
        for (size_t i=0;i<A.size();++i) s += std::conj(A[i])*B[i];
        return s;
        }

    // ket/bra (D,d_g,D) closed over their LEFT bond and physical legs
    // together, leaving the (right-ket, right-bra) pair open: result[r,R] =
    // sum_{l,p} ket[l,p,r]*conj(bra[l,p,R]) -- C++ analogue of pyitensor/
    // vumps.py's own `np.einsum('lor,loR->rR', ket, np.conj(bra))` (used
    // there with `bra` already `np.conj`-applied by the caller; this helper
    // conjugates `bra` itself instead, so callers pass the UN-conjugated
    // tensor, matching every other vx_* helper's convention).
    static std::vector<Cplx>
    vx_left_close(std::vector<Cplx> const& ket, std::vector<Cplx> const& bra, int D, int d_g)
        {
        std::vector<Cplx> X((size_t)D*D,Cplx(0,0));
        for (int r=0;r<D;++r)
        for (int R=0;R<D;++R)
            {
            Cplx acc(0,0);
            for (int l=0;l<D;++l)
            for (int p=0;p<d_g;++p)
                acc += ket[(l*d_g+p)*D+r]*std::conj(bra[(l*d_g+p)*D+R]);
            X[r*D+R] = acc;
            }
        return X;
        }

    // (I - phase*T + [projector])[x], the action itself -- written once
    // here so that the one-shot solve (vx_regularized_solve, right below)
    // and the cached resolvent (vx_resolvent_build/vx_resolvent_solve,
    // below that) can never drift apart. See vx_regularized_solve's own
    // comment for what the projector is for and when it is armed.
    static std::vector<Cplx>
    vx_regularized_action(int D, Cplx phase, std::vector<Cplx> const& E, bool from_left,
                           bool add_projector, std::vector<Cplx> const& proj_out,
                           std::vector<Cplx> const& proj_in, std::vector<Cplx> const& x)
        {
        auto Tx = from_left ? vx_apply_transfer_from_left(E,D,x) : vx_apply_transfer(E,D,x);
        std::vector<Cplx> out((size_t)D*D);
        for (int k=0;k<D*D;++k) out[k] = x[k] - phase*Tx[k];
        if (add_projector)
            {
            Cplx s = vx_trace_conjA_X(proj_in,x,D);
            for (int k=0;k<D*D;++k) out[k] += proj_out[k]*s;
            }
        return out;
        }

    // The regularized (I - phase*T + [projector]) linear solve shared by
    // pyitensor's own _solve_left_environment/_solve_right_environment
    // (VUMPS's own GL/GR) AND idmrg_excitations._channel_resolvent
    // (excitation ansatz's own GBL(k)/GBR(k)) -- see vumps.py's and
    // idmrg_excitations.py's own docstrings at those functions for the
    // full derivation of why the projector term is needed exactly when
    // phase==1 (T's own dominant eigenvalue sits exactly at 1 there) and
    // must be omitted otherwise (adding it when not needed would corrupt
    // an otherwise-nonsingular system). from_left selects
    // apply_transfer_from_left (true) or apply_transfer (false); T here
    // is always E's own "identity/no-operator" transfer tensor (E_id for
    // VUMPS's own GL/GR, E_RL/E_LR for the excitation ansatz's GBL/GBR).
    std::vector<Cplx>
    vx_regularized_solve(int D, Cplx phase, std::vector<Cplx> const& E, bool from_left,
                          std::vector<Cplx> const& proj_out, std::vector<Cplx> const& proj_in,
                          std::vector<Cplx> const& rhs) const
        {
        bool add_projector = std::abs(phase-Cplx(1.0,0.0)) < 1e-10;
        auto action = [&](std::vector<Cplx> const& x)->std::vector<Cplx>
            {
            return vx_regularized_action(D,phase,E,from_left,add_projector,
                                          proj_out,proj_in,x);
            };
        // vx_build_linear_map applies `action` D*D times purely to
        // MATERIALIZE the matrix, then vx_solve is another O(D^6) LU on it
        // -- the single largest cost in the grouped VUMPS iteration. Above
        // the threshold, solve the same operator matrix-free instead,
        // exactly as the multi-site path's own solve_reg already does.
        if (D*D > vms_dense_solve_max_)
            {
            bool ok=false;
            auto sol = vx_bicgstab(action,rhs,D*D,1e-12,20*D*D,ok);
            // Fall through to the dense path rather than trust a
            // non-converged iterate -- never less robust than before.
            if (ok) return sol;
            }
        auto Mat = vx_build_linear_map(D,action);
        return vx_solve(Mat,D*D,rhs);
        }

    // The same regularized map, built ONCE and kept with its LU
    // factorization, for the caller that solves with it many times over --
    // the excitation ansatz, whose GBL(k)/GBR(k) each solve twice per
    // application of H_eff(k) while one eigensolve applies H_eff(k)
    // hundreds of times, always with the same two maps (they depend on the
    // momentum and on the momentum-independent environment, never on the
    // excitation tensor B). See vumps_exc_resolvents for where that cache
    // lives, and pyitensor idmrg_excitations._channel_resolvent/
    // _resolvents_for for the Python original.
    //
    // vx_resolvent_dense_max_ is deliberately far above
    // vms_dense_solve_max_ (=256), even though both decide "dense or
    // matrix-free" on the same map, because the two callers amortize
    // differently -- exactly the split pyitensor makes between its own
    // _DENSE_SOLVE_MAX (64) and _RESOLVENT_DENSE_MAX (2048). A one-shot
    // solve has nothing to spread the O(D^6) build and factorization over,
    // so the dense route is pure overhead; a resolvent pays that once per
    // momentum and every later solve is two triangular solves, O(D^4),
    // which beats re-running BiCGSTAB to 1e-12 each time by a wide margin.
    // What sets the threshold here is therefore memory, not flops:
    // D*D=2048 means a (2048,2048) complex factorization, about 67 MB.
    static constexpr int vx_resolvent_dense_max_ = 2048;  // i.e. D <= 45

    static VxResolvent
    vx_resolvent_build(int D, Cplx phase, std::vector<Cplx> const& E, bool from_left,
                        std::vector<Cplx> const& proj_out, std::vector<Cplx> const& proj_in)
        {
        VxResolvent R;
        R.D = D; R.phase = phase; R.from_left = from_left;
        R.E = E; R.proj_out = proj_out; R.proj_in = proj_in;
        R.add_projector = std::abs(phase-Cplx(1.0,0.0)) < 1e-10;
        if (D*D <= vx_resolvent_dense_max_)
            {
            auto action = [&](std::vector<Cplx> const& x)->std::vector<Cplx>
                {
                return vx_regularized_action(R.D,R.phase,R.E,R.from_left,R.add_projector,
                                              R.proj_out,R.proj_in,x);
                };
            R.lu = vx_build_linear_map(D,action);
            vx_lu_factor(R.lu,D*D,R.piv);
            R.factored = true;
            // The transfer tensor is only ever needed to apply the map,
            // and nothing applies it once the factorization exists, so
            // drop it: it is a (D,D,D,D) array, 5 MB at D=24 and 65 MB at
            // the D=45 this threshold allows, held for as long as the
            // momentum is.
            R.E.clear();
            R.E.shrink_to_fit();
            }
        return R;
        }

    // One solve with a built resolvent. Below the threshold this is the
    // held factorization; above it nothing was ever formed, so it is the
    // same matrix-free BiCGSTAB (with the same dense fallback on
    // non-convergence) vx_regularized_solve itself runs there.
    static std::vector<Cplx>
    vx_resolvent_solve(VxResolvent const& R, std::vector<Cplx> const& rhs)
        {
        int n = R.D*R.D;
        if (R.factored) return vx_lu_solve(R.lu,R.piv,n,rhs);
        auto action = [&](std::vector<Cplx> const& x)->std::vector<Cplx>
            {
            return vx_regularized_action(R.D,R.phase,R.E,R.from_left,R.add_projector,
                                          R.proj_out,R.proj_in,x);
            };
        bool ok = false;
        auto sol = vx_bicgstab(action,rhs,n,1e-12,20*n,ok);
        if (ok) return sol;
        auto Mat = vx_build_linear_map(R.D,action);
        return vx_solve(Mat,n,rhs);
        }

    // Relative tolerances for the transfer-matrix dominant-eigenvalue
    // selection, mirroring pyitensor/idmrg.py's _DEGENERACY_RTOL and
    // _PERRON_TIE_RTOL. See _check_dominant_eigenvalue_nondegenerate's own
    // docstring there for the full reasoning. The short version:
    //
    // A magnitude-only test rejects legitimate period-p physics. A
    // transfer matrix's peripheral spectrum is rho*exp(2 pi i k / p) for a
    // period-p state, so a period-2 state (any half-filled/2k_F=pi chain,
    // and a gapless Heisenberg chain along some trajectories) carries an
    // eigenvalue at -rho whose magnitude approaches the leader's as the
    // correlation length diverges. Those are DISTINCT eigenvalues with
    // distinct eigenvectors -- nothing about them is ill-posed. Only a
    // repeated EIGENVALUE (the "cat state", both copies at +rho) is
    // genuinely ambiguous.
    //
    // Measured before this fix: the grouped VUMPS path here could not
    // complete a D=8 Heisenberg ground state at all ("every attempt at
    // D=4 failed (degenerate...)"), and on the pyitensor side the same
    // magnitude test killed ~42% of individual VUMPS attempts and ~16% of
    // whole solves on a half-filled free-fermion chain at D=16, where
    // every firing had the signature |lambda|=(1,0.999999999),
    // arg=(0,+-pi).
    static constexpr double vx_degeneracy_rtol_ = 1e-9;

    // Wider than vx_degeneracy_rtol_ on purpose: the observed tie sits at
    // exactly 1e-9, i.e. on that constant's own boundary, so reusing it
    // would leave the Perron selection decided by rounding.
    static constexpr double vx_perron_tie_rtol_ = 1e-6;

    // Reorder `order` (already sorted by descending |evals|) so that among
    // the entries tied in MAGNITUDE with the leader, the one with the
    // largest real part comes first -- the Perron root, the only member of
    // a peripheral spectrum whose eigenvector is the positive
    // (semidefinite) matrix every fixed-point caller treats as a density
    // matrix and divides by the trace of. Without this, which member comes
    // back is whatever the sort happened to do with a tie, so a period-2
    // state can hand out the -rho eigenvector as a "density matrix".
    static void
    vx_perron_reorder(std::vector<int>& order, std::vector<Cplx> const& evals)
        {
        if (order.size() < 2) return;
        double top = std::abs(evals[order[0]]);
        if (!(top > 0.0)) return;
        size_t ntied = 0;
        while (ntied < order.size()
               && std::abs(evals[order[ntied]]) >= (1.0-vx_perron_tie_rtol_)*top)
            ++ntied;
        if (ntied < 2) return;
        std::stable_sort(order.begin(), order.begin()+ntied,
                          [&](int a,int b)
                          { return evals[a].real() > evals[b].real(); });
        }

    // Degenerate means the same EIGENVALUE twice, not merely the same
    // magnitude -- see vx_degeneracy_rtol_ above.
    static void
    vx_check_perron_nondegenerate(Cplx a, Cplx b, std::string const& where)
        {
        if (std::abs(b-a) <= vx_degeneracy_rtol_*std::abs(a))
            throw ITError(where+": the transfer matrix's dominant eigenvalue is "
                           "genuinely degenerate (two copies of the same eigenvalue) "
                           "-- a single dominant fixed point is not well-defined here. "
                           "See pyitensor/idmrg.py's own "
                           "_check_dominant_eigenvalue_nondegenerate for the physical "
                           "reason (a \"cat state\" superposition of two branches with "
                           "matched per-site norm)");
        }

    // Eigenvalues/right-eigenvectors of a general (non-Hermitian) complex
    // n x n matrix via itensor::zgeev_wrapper, returning the dominant
    // (largest-|eigenvalue|) pair -- C++ analogue of pyitensor idmrg.py's
    // own eig()+argsort dominant-eigenvalue selection, including the same
    // near-degeneracy guard (_DEGENERACY_RTOL=1e-9, see
    // _check_dominant_eigenvalue_nondegenerate's own extensive docstring
    // for why this threshold, not a looser one, was chosen).
    static std::pair<Cplx,std::vector<Cplx>>
    vx_dominant_eig(std::vector<Cplx> const& T_row, int n)
        {
        std::vector<Cplx> Acol((size_t)n*n);
        for (int i=0;i<n;++i)
        for (int j=0;j<n;++j)
            Acol[i+j*n] = T_row[i*n+j];
        std::vector<Cplx> evals(n), vl(1,Cplx(0,0)), vr((size_t)n*n,Cplx(0,0));
        auto info = zgeev_wrapper('N','V',n,Acol.data(),evals.data(),vl.data(),vr.data());
        if (info!=0)
            throw ITError("Chain::vumps: zgeev_wrapper failed (info="+std::to_string(info)+")");
        std::vector<int> order(n);
        for (int i=0;i<n;++i) order[i]=i;
        std::sort(order.begin(),order.end(),
                  [&](int a,int b){ return std::abs(evals[a]) > std::abs(evals[b]); });
        vx_perron_reorder(order,evals);
        if (n>1) vx_check_perron_nondegenerate(evals[order[0]],evals[order[1]],
                                                "Chain::vumps");
        int idx = order[0];
        std::vector<Cplx> vec(n);
        for (int i=0;i<n;++i) vec[i] = vr[i + (size_t)idx*n];
        return {evals[idx], vec};
        }

    // (eta, v): the dominant eigenpair of the transfer tensor E acting
    // either from the right (from_left=false, apply_transfer) or from the
    // left (from_left=true, apply_transfer_from_left), dense below
    // vx_dense_eig_max_ and matrix-free restarted Arnoldi above it.
    //
    // The dense route is O(D^6) -- zgeev on the whole (D^2,D^2) matrix --
    // and it runs TWICE per VUMPS iteration (once per side), which is what
    // made the grouped n_uc<=2 path far slower than the pure-Python one it
    // ports. The multi-site (vms_*) path already went matrix-free for
    // exactly this reason; this brings the grouped path in line, reusing
    // the same ic_arnoldi_dominant rather than a second implementation.
    //
    // The left case uses the from-left ACTION rather than materializing
    // E's transpose: transposing is itself O(D^4) storage and defeats the
    // point of never forming the matrix.
    //
    // Below the threshold nothing changes -- the small cases every v3
    // VUMPS test was validated against stay bit-identical to the dense
    // path they were validated on.
    static std::pair<Cplx,std::vector<Cplx>>
    vx_dominant_pair(std::vector<Cplx> const& E, int D, bool from_left)
        {
        int n = D*D;
        if (n <= vx_dense_eig_max_)
            {
            if (!from_left) return vx_dominant_eig(E,n);
            std::vector<Cplx> Et((size_t)n*n);
            for (int i=0;i<n;++i)
            for (int j=0;j<n;++j)
                Et[(size_t)i*n+j] = E[(size_t)j*n+i];
            return vx_dominant_eig(Et,n);
            }
        auto act = [&](std::vector<Cplx> const& x)
            {
            return from_left ? vx_apply_transfer_from_left(E,D,x)
                             : vx_apply_transfer(E,D,x);
            };
        Cplx eta(0,0), eta1(0,0);
        std::vector<Cplx> vec;
        ic_arnoldi_dominant(act,n,eta,eta1,vec);
        vx_check_perron_nondegenerate(eta,eta1,"Chain::vumps");
        return {eta,vec};
        }

    // The fixed points a mixed-gauge state HAS, read straight off its bond
    // matrix: sum_p AL_p (C C^dag) AL_p^dag = C C^dag, and the mirror
    // statement for AR and C^dag C. Trace-normalized, like the eigensolver
    // route they stand in for.
    //
    // This is the candidate both environment builders PREFER, via
    // vx_choose_fixed_point -- see that function for the dispatch and for
    // why the preference (rather than the failure-fallback ordering this
    // comment used to describe) is the fix for a confirmed silent
    // wrongness. What follows is why this candidate is the right answer,
    // which is the part that does not depend on when it is reached.
    //
    // vx_check_perron_nondegenerate exists for a real pathology (a "cat
    // state": two branches with matched, nonzero per-site norm, where no
    // single dominant fixed point is meaningful), but a degenerate
    // dominant eigenvalue has a second, entirely benign cause it cannot
    // tell apart:
    // REDUNDANT BOND DIMENSION. A state that needs fewer directions than
    // it was given leaves the extra ones with no weight, and the transfer
    // matrix picks up a decoupled unimodular block. Reachable for any model
    // whose exact ground state is smaller than the requested D -- a
    // field-polarized chain (exactly D=1), AKLT above D=2, any gapped model
    // asked for more bond dimension than it needs -- i.e. routinely.
    //
    // Confirmed directly: a field-polarized long-range chain converged to
    // exactly that shape on the SEQUENTIAL solver (its AL-transfer spectrum
    // came back (1,0),(1,0) plus two more unimodular eigenvalues, and the
    // pure-Python reference's converged C had singular values [1,0]), and
    // every attempt at D>=2 was rejected -- while itensor_version="python"
    // returned the exact energy. The GROUPED path walks the same edge and
    // survived only by never landing exactly on it (its second eigenvalue
    // was measured at 0.99996 on the same model, just outside
    // vx_degeneracy_rtol_). "Survived" meaning it did not raise: it was
    // later measured returning energies BELOW the exact variational
    // minimum on that same edge, which is what vx_choose_fixed_point
    // exists for.
    //
    // Answering HERE rather than loosening the guard is deliberate, and so
    // is NOT deciding on a redundancy test. A threshold on C's own weight
    // spectrum was tried first and is the wrong shape: the ambiguity
    // appears mid-convergence, where the redundant direction is still on
    // its way down, so the ratio it would catch is a moving number
    // (measured at 2.7e-9, 1.2e-4 and 1.6e-2 on three cells of the same
    // model) with no defensible cutoff. What is defensible is that C C^dag
    // is the right answer in BOTH cases: for redundancy it is the exact
    // fixed point, and for a genuine cat state it is the branch mixture --
    // which is also what an unchecked eigensolver returns, except that the
    // eigensolver may instead return an arbitrary single branch, with its
    // own (wrong) energy. So this is never worse than the eigensolver, and
    // vx_choose_fixed_point decides between them on a residual that is 0
    // by an exact identity rather than on any magnitude.
    //
    // Two checks say it is the RIGHT element rather than merely a harmless
    // one, which matters because vms_grow_init embeds the resulting tensors
    // into the next rung of the D-ramp -- a wrong fixed point would be
    // carried forward and show up as drift with D. It does not: a polarized
    // chain stays exact through D=16 across seven cell/reach combinations,
    // and AKLT -- whose exact state is genuinely entangled at D=2, so a
    // wrongly-selected branch would carry its own energy rather than the
    // ground state's -- returns -2/3 at D=3 and D=4 on both the grouped and
    // the sequential path, agreeing with itensor_version="python" to 1e-10
    // (tests/test_vumps_redundant_bond_dimension.py).
    static std::pair<std::vector<Cplx>,std::vector<Cplx>>
    vx_bond_fixed_points(std::vector<Cplx> const& C, int D)
        {
        std::vector<Cplx> r((size_t)D*D,Cplx(0,0)), l((size_t)D*D,Cplx(0,0));
        for (int i=0;i<D;++i)
        for (int j=0;j<D;++j)
            {
            Cplx ar(0,0), al(0,0);
            for (int k=0;k<D;++k)
                {
                ar += C[i*D+k]*std::conj(C[j*D+k]);   // (C C^dag)_ij
                al += std::conj(C[k*D+i])*C[k*D+j];   // (C^dag C)_ij
                }
            // The LEFT one is conj(C^dag C), not C^dag C -- i.e. the
            // transpose, C^dag C being Hermitian. That conjugate is this
            // codebase's X[ket,bra] index ordering doing its work, the
            // same one pyitensor/vumps_ms.py's _bond_fixed_points carries
            // (`np.conj(C.conj().T @ C)`), and it was MISSING here until
            // vx_fixed_point_residual started reading this candidate
            // rather than taking it on faith. Measured on the polarized
            // cell at D=6, at convergence: this orientation reproduces
            // itself under the AR transfer to 4e-15 (grouped 3e-15) and
            // its transpose to 0.38-0.53, against the eigensolver's own
            // 5e-16 -- so the transposed one was not a near miss.
            //
            // It was invisible for as long as this function was reached
            // only from a `catch`, and on the models it had been
            // exercised on: a field-polarized chain's converged C is real
            // diagonal and AKLT's is real, and for a real symmetric
            // C^dag C the two orientations coincide. Only a complex C
            // tells them apart -- which VUMPS's own random complex start
            // produces on every model, so this mattered everywhere the
            // fallback actually fired on an unconverged cell.
            r[i*D+j] = ar; l[i*D+j] = std::conj(al);
            }
        Cplx tr_r(0,0), tr_l(0,0);
        for (int i=0;i<D;++i) { tr_r += r[i*D+i]; tr_l += l[i*D+i]; }
        if (std::abs(tr_r) > 1e-300) for (auto& z : r) z /= tr_r;
        if (std::abs(tr_l) > 1e-300) for (auto& z : l) z /= tr_l;
        return {r,l};
        }

    using VxAction = std::function<std::vector<Cplx>(std::vector<Cplx> const&)>;

    // max|act(M)/tr(act(M)) - M| -- exactly 0 when M is a fixed point of
    // act, and the one quantity that says whether vx_bond_fixed_points'
    // algebraic identity actually holds for the tensors in hand. C++
    // analogue of pyitensor/vumps_ms.py's _fixed_point_residual.
    static double
    vx_fixed_point_residual(std::vector<Cplx> const& M, int D, VxAction const& act)
        {
        auto Y = act(M);
        Cplx tr(0,0);
        for (int i=0;i<D;++i) tr += Y[(size_t)i*D+i];
        if (std::abs(tr) < 1e-300) return std::numeric_limits<double>::infinity();
        double res = 0.0;
        for (size_t k=0;k<M.size();++k)
            res = std::max(res,std::abs(Y[k]/tr - M[k]));
        return res;
        }

    // Residual below which the state's own bond fixed point is accepted
    // as THE fixed point, with no eigensolve at all. This is a yes/no test
    // on a quantity that is 0 by an exact algebraic identity whenever the
    // mixed-gauge relation AL C = C AR holds -- not a tuning knob, and
    // emphatically NOT the C-weight-spectrum ratio vx_bond_fixed_points'
    // own comment rejects as "a moving number with no defensible cutoff".
    // Same value, and the same reasoning, as
    // pyitensor/vumps_ms.py::_BOND_FP_RESIDUAL_TOL, whose own measurements
    // put the residual at ~1e-16 once the gauge relation holds and
    // 1e-5..0.8 while it does not, i.e. this sits in the middle of a
    // ten-decade gap.
    static constexpr double vx_bond_fp_residual_tol_ = 1e-6;

    // The one fixed-point selection both environment builders use:
    // BOND-CANDIDATE-FIRST, with the eigensolver as the mid-approach
    // fallback and a residual cross-check between the two.
    //
    // `act` applies the transfer map whose fixed point is wanted;
    // `eigensolve` returns that map's dominant fixed point, already
    // trace-normalized and Hermitized, and may throw ITError; `bond` is
    // vx_bond_fixed_points' candidate for this side, or empty when the
    // caller holds no C.
    //
    // The ORDERING is the whole point, and it is what
    // docs/known_issue_v3_vumps_variational_floor.md was about. Both
    // builders used to reach vx_bond_fixed_points only from a
    // `catch (ITError const&)`, i.e. the candidate was a FAILURE FALLBACK,
    // taken when vx_check_perron_nondegenerate raised and not when that
    // guard passed on an eigenvector that was nonetheless an arbitrary
    // element of a NEAR-degenerate subspace. Under redundant bond
    // dimension -- any model whose exact state is smaller than the
    // requested D -- that is the common case and nothing threw: measured
    // on the field-polarized cell that known-issue file uses, 13 of 80
    // grouped runs at D=6 and 5 of 30 sequential ones returned an energy
    // BELOW the exact variational minimum (worst 4.0e-08 and 2.3e-04),
    // through the ordinary public gs_energy() and with converged=True.
    // Preferring the candidate whenever it reproduces itself fixes that at
    // the root rather than widening a guard, and at convergence it also
    // means no eigensolve runs on either side at all.
    //
    // Note what is NOT defensible and must not be reintroduced: a
    // threshold on C's own weight spectrum to tell benign redundancy from
    // a genuine cat state. See vx_bond_fixed_points' comment for the three
    // measurements that killed that idea. The residual is defensible
    // because it tests an identity, not a magnitude.
    static std::vector<Cplx>
    vx_choose_fixed_point(VxAction const& act,
                           std::function<std::vector<Cplx>()> const& eigensolve,
                           std::vector<Cplx> const& bond, int D)
        {
        double res_bond = bond.empty()
                          ? std::numeric_limits<double>::infinity()
                          : vx_fixed_point_residual(bond,D,act);
        if (res_bond <= vx_bond_fp_residual_tol_) return bond;
        std::vector<Cplx> cand;
        try { cand = eigensolve(); }
        catch (ITError const&)
            {
            // The degeneracy guard, the zero-trace guard or zgeev itself.
            // With no candidate to fall back on this is the caller's own
            // error, exactly as before.
            if (bond.empty()) throw;
            return bond;
            }
        // Both are candidates for the same fixed point; keep whichever
        // reproduces itself better rather than trusting either by fiat.
        if (!bond.empty()
            && res_bond <= vx_fixed_point_residual(cand,D,act))
            return bond;
        return cand;
        }

    // Dominant fixed point of a transfer map given only by its action, for
    // the sizes where no (D,D,D,D) tensor is formed: restarted Arnoldi, the
    // degeneracy guard and the trace-1 normalization of
    // vx_dominant_right_fixed_point/vx_dominant_left_fixed_point below.
    static std::vector<Cplx>
    vx_action_fixed_point(VxAction const& act, int D)
        {
        Cplx eta(0,0), eta1(0,0);
        std::vector<Cplx> vec;
        ic_arnoldi_dominant(act,D*D,eta,eta1,vec);
        vx_check_perron_nondegenerate(eta,eta1,"Chain::vumps");
        Cplx tr(0,0);
        for (int i=0;i<D;++i) tr += vec[(size_t)i*D+i];
        if (std::abs(tr) < 1e-13)
            throw ITError("Chain::vumps: dominant fixed point has ~zero trace -- "
                           "degenerate/ill-defined normalization");
        for (auto & v : vec) v /= tr;
        return vec;
        }

    // Dominant RIGHT fixed point rho of transfer tensor E (apply_transfer(E,rho)=eta*rho),
    // normalized to trace(rho)=1 -- C++ analogue of pyitensor idmrg.py's
    // _dominant_right_fixed_point. E's own row-major (l,L,r,R) flattening
    // already IS the (D*D,D*D) matrix vx_dominant_eig needs (see this
    // section's own top comment) -- no reshaping.
    static std::pair<std::vector<Cplx>,Cplx>
    vx_dominant_right_fixed_point(std::vector<Cplx> const& E, int D)
        {
        auto [eta,vec] = vx_dominant_pair(E,D,false);
        Cplx tr(0,0);
        for (int i=0;i<D;++i) tr += vec[i*D+i];
        if (std::abs(tr) < 1e-13)
            throw ITError("Chain::vumps: dominant right fixed point has ~zero trace -- "
                           "degenerate/ill-defined normalization");
        for (auto & v : vec) v /= tr;
        return {vec,eta};
        }

    // Dominant LEFT fixed point (the right eigenvector of E's own
    // transpose, as an (n,n) matrix) -- C++ analogue of pyitensor idmrg.py's
    // _dominant_left_fixed_point.
    static std::pair<std::vector<Cplx>,Cplx>
    vx_dominant_left_fixed_point(std::vector<Cplx> const& E, int D)
        {
        auto [eta,vec] = vx_dominant_pair(E,D,true);
        Cplx tr(0,0);
        for (int i=0;i<D;++i) tr += vec[i*D+i];
        if (std::abs(tr) < 1e-13)
            throw ITError("Chain::vumps: dominant left fixed point has ~zero trace -- "
                           "degenerate/ill-defined normalization");
        for (auto & v : vec) v /= tr;
        return {vec,eta};
        }

    // Mixed-transfer fixed points (r,l), normalized so trace(l@r)=1 --
    // C++ analogue of pyitensor idmrg_excitations._mixed_fixed_points,
    // including its own |eta|~=1 convergence sanity check.
    static std::pair<std::vector<Cplx>,std::vector<Cplx>>
    vx_mixed_fixed_points(std::vector<Cplx> const& E, int D)
        {
        auto [r,eta_r] = vx_dominant_right_fixed_point(E,D);
        auto [l,eta_l] = vx_dominant_left_fixed_point(E,D);
        for (Cplx eta : {eta_r,eta_l})
            if (std::abs(std::abs(eta)-1.0) > 1e-6)
                throw ITError("Chain::vumps: the mixed transfer tensor's dominant "
                               "eigenvalue magnitude is not close to 1 -- the VUMPS "
                               "ground state this excitation environment was built "
                               "from is not well converged");
        Cplx norm(0,0);
        for (int i=0;i<D;++i)
        for (int k=0;k<D;++k)
            norm += l[i*D+k]*r[k*D+i]; // trace(l@r)
        std::vector<Cplx> l2 = l;
        for (auto & v : l2) v /= norm;
        return {r,l2};
        }

    // Economy ("thin") SVD A=U*diag(s)*Vt (A: m x n row-major, k=min(m,n),
    // U: m x k, Vt: k x n, both row-major on return) via itensor::
    // zgesvd_wrapper('S',...).
    static std::pair<std::vector<Cplx>,std::vector<Cplx>>
    vx_economy_svd(std::vector<Cplx> const& A_row, int m, int n)
        {
        int k = std::min(m,n);
        std::vector<Cplx> Acol((size_t)m*n);
        for (int i=0;i<m;++i)
        for (int j=0;j<n;++j)
            Acol[i+j*m] = A_row[i*n+j];
        std::vector<LAPACK_REAL> s(k);
        std::vector<Cplx> Ucol((size_t)m*k), Vtcol((size_t)k*n);
        char jobz = 'S';
        LAPACK_INT mm=m, nn=n, info=0;
        zgesvd_wrapper(&jobz,&mm,&nn,Acol.data(),s.data(),Ucol.data(),Vtcol.data(),&info);
        if (info!=0)
            throw ITError("Chain::vumps: zgesvd_wrapper failed (info="+std::to_string(info)+")");
        std::vector<Cplx> U_row((size_t)m*k), Vt_row((size_t)k*n);
        for (int i=0;i<m;++i) for (int j=0;j<k;++j) U_row[i*k+j] = Ucol[i+(size_t)j*m];
        for (int i=0;i<k;++i) for (int j=0;j<n;++j) Vt_row[i*n+j] = Vtcol[i+(size_t)j*k];
        return {U_row,Vt_row};
        }

    // Full SVD's U factor only (m x m, row-major) via itensor::
    // zgesvd_wrapper('A',...) -- requires m>=n (only ever called on a
    // (D*d_g,D) matrix with d_g>=1, so this always holds); used only to
    // extract a null-space isometry (vumps_null_space_left below) from
    // U's own columns beyond the first n.
    static std::vector<Cplx>
    vx_full_svd_U(std::vector<Cplx> const& A_row, int m, int n)
        {
        if (m<n) throw std::runtime_error("Chain::vumps: vx_full_svd_U requires m>=n (internal precondition)");
        std::vector<Cplx> Acol((size_t)m*n);
        for (int i=0;i<m;++i)
        for (int j=0;j<n;++j)
            Acol[i+j*m] = A_row[i*n+j];
        int l = std::min(m,n);
        std::vector<LAPACK_REAL> s(l);
        std::vector<Cplx> Ucol((size_t)m*m), Vtcol((size_t)l*n);
        char jobz = 'A';
        LAPACK_INT mm=m, nn=n, info=0;
        zgesvd_wrapper(&jobz,&mm,&nn,Acol.data(),s.data(),Ucol.data(),Vtcol.data(),&info);
        if (info!=0)
            throw ITError("Chain::vumps: zgesvd_wrapper (full U) failed (info="+
                           std::to_string(info)+")");
        std::vector<Cplx> U_row((size_t)m*m);
        for (int i=0;i<m;++i) for (int j=0;j<m;++j) U_row[i*m+j] = Ucol[i+(size_t)j*m];
        return U_row;
        }

    // Lowest eigenpair of a Hermitian n x n matrix (row-major) via
    // itensor::zheev_wrapper -- used in place of pyitensor's own Lanczos
    // (dmrg._lanczos_ground_state) for VUMPS's own H_AC/H_C solves: D and
    // d_g are always small enough here (n_uc<=2, reach<=1 bonds) that
    // exact dense diagonalization every outer iteration is both simpler
    // and at least as robust as a truncated Krylov solve (no separate
    // Krylov-dimension knob to tune), at the cost of O(n^3) instead of
    // O(n^2) per outer iteration -- negligible at the bond dimensions
    // this port targets.
    static std::pair<double,std::vector<Cplx>>
    vx_hermitian_ground_state(std::vector<Cplx> const& H_row, int n)
        {
        std::vector<Cplx> Acol((size_t)n*n);
        for (int i=0;i<n;++i)
        for (int j=0;j<n;++j)
            Acol[i+j*n] = H_row[i*n+j];
        std::vector<LAPACK_REAL> d(n);
        auto info = zheev_wrapper(n,Acol.data(),d.data());
        if (info!=0)
            throw ITError("Chain::vumps: zheev_wrapper failed (info="+std::to_string(info)+")");
        std::vector<Cplx> evec(n);
        for (int i=0;i<n;++i) evec[i] = Acol[i]; // column 0 (ascending eigenvalues)
        return {d[0], evec};
        }

    // All eigenvalues (ascending) of a Hermitian n x n matrix.
    static std::vector<double>
    vx_hermitian_eigvals(std::vector<Cplx> const& H_row, int n)
        {
        std::vector<Cplx> Acol((size_t)n*n);
        for (int i=0;i<n;++i)
        for (int j=0;j<n;++j)
            Acol[i+j*n] = H_row[i*n+j];
        std::vector<LAPACK_REAL> d(n);
        auto info = zheev_wrapper(n,Acol.data(),d.data());
        if (info!=0)
            throw ITError("Chain::vumps: zheev_wrapper failed (info="+std::to_string(info)+")");
        return d;
        }

    // Modified Gram-Schmidt orthonormalization of A's own columns (A: m x
    // n row-major, m>=n, assumed full column rank) -- used only to build
    // an exactly isometric VUMPS initial guess. This is a DELIBERATE
    // simplification relative to pyitensor/vumps.py's own
    // _random_initial_state/_grow_initial_state (which reuse idmrg.py's
    // fixed-point-based _canonicalize_periodic): any exactly isometric
    // starting AL0/AR0 is an equally valid VUMPS starting point -- the
    // VUMPS iteration itself (not the initialization method) is what
    // drives (AL,AR,C) to a self-consistent, Hamiltonian-optimal fixed
    // point (see pyitensor/vumps.py's own module docstring, step 5, and
    // its "crude, mutually-INconsistent starting point" comment on
    // _random_initial_state itself) -- so this port does not need to
    // reproduce _canonicalize_periodic's own considerably more involved
    // two-sided fixed-point/PSD-square-root/SVD-truncation machinery
    // (whose only role, for VUMPS init, would be to ALSO produce an
    // isometric tensor -- ordinary Gram-Schmidt already guarantees that,
    // exactly, without needing any of the transfer-matrix fixed-point
    // machinery _canonicalize_periodic uses for a different purpose --
    // general-n_uc apply_mpo/imps_sum bond truncation, not relevant here
    // since VUMPS builds AL/AR from scratch at the target D directly).
    static std::vector<Cplx>
    vx_gram_schmidt_columns(std::vector<Cplx> A, int m, int n)
        {
        for (int j=0;j<n;++j)
            {
            for (int p=0;p<j;++p)
                {
                Cplx dot(0,0);
                for (int i=0;i<m;++i) dot += std::conj(A[i*n+p])*A[i*n+j];
                for (int i=0;i<m;++i) A[i*n+j] -= dot*A[i*n+p];
                }
            double nrm=0.0;
            for (int i=0;i<m;++i) nrm += std::norm(A[i*n+j]);
            nrm = std::sqrt(nrm);
            if (nrm < 1e-12)
                throw ITError("Chain::vumps: a random initial tensor's column became "
                               "~0 under Gram-Schmidt (extremely unlikely for a genuine "
                               "random start) -- retry");
            for (int i=0;i<m;++i) A[i*n+j] /= nrm;
            }
        return A;
        }

    // (D,d_g,D) with its (left,right) bond legs swapped -- pyitensor's
    // own transpose(A,(2,1,0)) trick (see _random_initial_state's own
    // comment for why this turns a left-canonicalization into a
    // right-canonical tensor once swapped back).
    static std::vector<Cplx>
    vx_transpose_lr(std::vector<Cplx> const& A, int D, int d_g)
        {
        std::vector<Cplx> Y((size_t)D*d_g*D);
        for (int l=0;l<D;++l)
        for (int p=0;p<d_g;++p)
        for (int r=0;r<D;++r)
            Y[(r*d_g+p)*D+l] = A[(l*d_g+p)*D+r];
        return Y;
        }

    // A raw (D,d_g,D) random tensor, optionally seeded by embedding a
    // smaller (D_old,d_g,D_old) already-good tensor into its top-left
    // block plus small noise everywhere (including the embedded block) --
    // pyitensor's own _random_raw_tensor.
    static std::vector<Cplx>
    vx_random_raw_tensor(int D, int d_g, std::mt19937_64& rng,
                          std::vector<Cplx> const* seed=nullptr, int D_old=0,
                          double noise=0.05)
        {
        std::normal_distribution<double> nd(0.0,1.0);
        std::vector<Cplx> A0((size_t)D*d_g*D);
        for (auto & v : A0) v = noise*Cplx(nd(rng),nd(rng));
        if (seed)
            for (int l=0;l<D_old;++l)
            for (int p=0;p<d_g;++p)
            for (int r=0;r<D_old;++r)
                A0[(l*d_g+p)*D+r] += (*seed)[(l*d_g+p)*D_old+r];
        return A0;
        }

    // Fresh (AL0,AR0,C0=I) from pure random noise -- pyitensor's own
    // _random_initial_state.
    static VumpsInit
    vumps_random_init(int D, int d_g, std::mt19937_64& rng)
        {
        auto A0 = vx_random_raw_tensor(D,d_g,rng);
        auto AL0 = vx_gram_schmidt_columns(A0,D*d_g,D);
        auto A0_rev = vx_transpose_lr(A0,D,d_g);
        auto AL0_rev = vx_gram_schmidt_columns(A0_rev,D*d_g,D);
        auto AR0 = vx_transpose_lr(AL0_rev,D,d_g);
        VumpsInit out; out.AL=AL0; out.AR=AR0; out.C=vx_eye(D);
        return out;
        }

    // (AL0,AR0,C0=I) at bond dimension D, warm-started by embedding a
    // smaller, already-converged D_old<D solution -- pyitensor's own
    // _grow_initial_state. See vumps_ground_state's own docstring for why
    // this D-ramp warm start matters (single-shot VUMPS from a purely
    // random D>1 start is documented, in pyitensor/vumps.py, to reliably
    // land at a worse-than-smaller-D energy).
    static VumpsInit
    vumps_grow_init(int D, int d_g, int D_old,
                     std::vector<Cplx> const& AL_old, std::vector<Cplx> const& AR_old,
                     std::mt19937_64& rng)
        {
        auto A0 = vx_random_raw_tensor(D,d_g,rng,&AL_old,D_old);
        auto AL0 = vx_gram_schmidt_columns(A0,D*d_g,D);
        auto AR_old_rev = vx_transpose_lr(AR_old,D_old,d_g);
        auto A0rev = vx_random_raw_tensor(D,d_g,rng,&AR_old_rev,D_old);
        auto AL0_rev = vx_gram_schmidt_columns(A0rev,D*d_g,D);
        auto AR0 = vx_transpose_lr(AL0_rev,D,d_g);
        VumpsInit out; out.AL=AL0; out.AR=AR0; out.C=vx_eye(D);
        return out;
        }

    // AC = AL@C -- einsum('lpm,mr->lpr',AL,C).
    static std::vector<Cplx>
    vumps_compose_AL_C(std::vector<Cplx> const& AL, std::vector<Cplx> const& C, int D, int d_g)
        {
        std::vector<Cplx> AC((size_t)D*d_g*D,Cplx(0,0));
        for (int l=0;l<D;++l)
        for (int p=0;p<d_g;++p)
        for (int r=0;r<D;++r)
            {
            Cplx acc(0,0);
            for (int m=0;m<D;++m) acc += AL[(l*d_g+p)*D+m]*C[m*D+r];
            AC[(l*d_g+p)*D+r] = acc;
            }
        return AC;
        }

    // The d_g x d_g grouped-supersite operator matrix (M[i,o] convention,
    // same as idmrg_op_dense/vumps_onsite_matrix) obtained by placing each
    // ops_by_pos[p] (a dense d_p x d_p M[i,o] matrix) at sub-site p of the
    // n_uc-site unit cell and identity everywhere else, combined via a
    // Kronecker product in the SAME sequential (site 0 slowest-varying,
    // site n_uc-1 fastest-varying) order vumps_group_automaton itself uses
    // to build the grouped physical index (its own `pi = si0*d1+si1`) --
    // C++ analogue of pyitensor/vumps.py's own `_embed_group_operator`
    // (there built via `np.kron`, which produces exactly this row-major
    // layout for a chain of per-site (in,out) matrices). ops_by_pos may
    // name a given position at most once -- composing two operators at one
    // physical site (e.g. two_point_correlator's own r=0 same-site case)
    // is the caller's job (an ordinary d_p x d_p matrix product via
    // idmrg_matmul before calling this), not something this function does.
    std::vector<Cplx>
    vumps_embed_group_operator(std::map<int,std::vector<Cplx>> const& ops_by_pos) const
        {
        int n_uc = sites_.length();
        std::vector<Cplx> M;
        int dm = 1;
        for (int p=0;p<n_uc;++p)
            {
            int dn = dim(sites_.si(p+1));
            auto it = ops_by_pos.find(p);
            std::vector<Cplx> mat = (it != ops_by_pos.end()) ? it->second : vx_eye(dn);
            if (p==0) { M = std::move(mat); dm = dn; continue; }
            std::vector<Cplx> Mnew((size_t)dm*dn*dm*dn,Cplx(0,0));
            for (int i0=0;i0<dm;++i0)
            for (int j0=0;j0<dm;++j0)
            for (int i1=0;i1<dn;++i1)
            for (int j1=0;j1<dn;++j1)
                Mnew[(i0*dn+i1)*(dm*dn)+(j0*dn+j1)] = M[i0*dm+j0]*mat[i1*dn+j1];
            M = std::move(Mnew);
            dm = dm*dn;
            }
        return M;
        }

    // Above this, the multi-site environment's regularized solve goes
    // matrix-free (vx_bicgstab); at or below it the dense build+LU is
    // cheaper and is kept. Same shape of split, and the same reason, as
    // ic_dense_eig_max_ and vx_dense_eig_max_ above -- and the same reason
    // pyitensor's own _solve_linear_map switches to GMRES past
    // _DENSE_SOLVE_MAX. vx_regularized_solve's dense route costs D^2
    // applications of the action to BUILD the matrix plus an O(D^6) LU to
    // solve it, twice per outer iteration, on every rung of the D-ramp:
    // measured on a 3-site TFIM cell, D=24 took 64.7s against the
    // pure-Python backend's 9.4s with everything else already fixed.
    static constexpr int vms_dense_solve_max_ = 256;   // i.e. D <= 16

    // Matrix-free BiCGSTAB for a general (non-Hermitian) linear map given
    // only by its action on a flat length-n complex vector. Returns the
    // solution and sets `ok` -- a caller that gets ok=false is expected to
    // fall back to the dense path rather than trust the result, exactly as
    // pyitensor's _solve_linear_map falls back when GMRES does not
    // converge, so this is never LESS robust than the solve it replaces.
    template <typename Fn>
    static std::vector<Cplx>
    vx_bicgstab(Fn&& A, std::vector<Cplx> const& b, int n, double tol,
                 int maxit, bool& ok)
        {
        auto dot = [](std::vector<Cplx> const& x, std::vector<Cplx> const& y)
            {
            Cplx s(0,0);
            for (size_t i=0;i<x.size();++i) s += std::conj(x[i])*y[i];
            return s;
            };
        auto nrm = [&](std::vector<Cplx> const& x)
            { return std::sqrt(std::abs(dot(x,x))); };

        double bnorm = nrm(b);
        ok = false;
        std::vector<Cplx> x(n,Cplx(0,0));
        if (bnorm <= 0.0) { ok = true; return x; }
        std::vector<Cplx> r = b, rhat = b;
        std::vector<Cplx> v(n,Cplx(0,0)), p(n,Cplx(0,0));
        Cplx rho(1,0), alpha(1,0), omega(1,0);
        for (int it=0; it<maxit; ++it)
            {
            Cplx rho_new = dot(rhat,r);
            if (std::abs(rho_new) < 1e-300) return x;         // breakdown
            if (it==0)
                p = r;
            else
                {
                Cplx beta = (rho_new/rho)*(alpha/omega);
                for (int i=0;i<n;++i) p[i] = r[i] + beta*(p[i] - omega*v[i]);
                }
            v = A(p);
            Cplx den = dot(rhat,v);
            if (std::abs(den) < 1e-300) return x;             // breakdown
            alpha = rho_new/den;
            std::vector<Cplx> sv(n);
            for (int i=0;i<n;++i) sv[i] = r[i] - alpha*v[i];
            if (nrm(sv) < tol*bnorm)
                {
                for (int i=0;i<n;++i) x[i] += alpha*p[i];
                ok = true;
                return x;
                }
            auto t = A(sv);
            Cplx tt = dot(t,t);
            if (std::abs(tt) < 1e-300) return x;              // breakdown
            omega = dot(t,sv)/tt;
            for (int i=0;i<n;++i) x[i] += alpha*p[i] + omega*sv[i];
            for (int i=0;i<n;++i) r[i] = sv[i] - omega*t[i];
            if (nrm(r) < tol*bnorm) { ok = true; return x; }
            if (std::abs(omega) < 1e-300) return x;           // breakdown
            rho = rho_new;
            }
        return x;
        }

    // vx_bicgstab from the start x0 (empty for none): the correction is
    // solved for, to the residual tol*||b|| of the whole.
    template <typename Fn>
    static std::vector<Cplx>
    vx_bicgstab_from(Fn&& A, std::vector<Cplx> const& b,
                      std::vector<Cplx> const& x0, int n, double tol,
                      int maxit, bool& ok)
        {
        auto nrm = [](std::vector<Cplx> const& x)
            {
            double s = 0.0;
            for (auto const& z : x) s += std::norm(z);
            return std::sqrt(s);
            };
        double bnorm = nrm(b);
        if ((int)x0.size() != n || bnorm <= 0.0)
            return vx_bicgstab(A,b,n,tol,maxit,ok);
        std::vector<Cplx> r = A(x0);
        for (int i=0;i<n;++i) r[i] = b[i] - r[i];
        double rnorm = nrm(r);
        if (rnorm <= tol*bnorm) { ok = true; return x0; }
        if (!(rnorm < bnorm)) return vx_bicgstab(A,b,n,tol,maxit,ok);
        auto x = vx_bicgstab(A,r,n,tol*bnorm/rnorm,maxit,ok);
        for (int i=0;i<n;++i) x[i] += x0[i];
        return x;
        }

    static constexpr int _vms_S = 0;   // automaton channel indices,
    static constexpr int _vms_F = 1;   // idmrg_build_row's convention

    // ==== Sequential multi-site VUMPS (any n_uc) =========================
    //
    // C++ port of pyitensor/vumps_ms.py -- see that module's own docstring
    // for the algorithm and the literature. In one line: the grouped route
    // right below folds the whole cell into one supersite of dimension
    // prod(d_p), which is exponential in the cell size and is why this
    // backend capped n_uc at 2; the sequential algorithm instead keeps a
    // LIST of per-site tensors and sweeps the cell, solving one H_AC[n] per
    // site and one H_C[n] per bond, at a cost linear in n_uc.
    //
    // The environments are fully channel-resolved here (one (D,D) matrix
    // per automaton channel, per bond) rather than the grouped path's
    // reach-1 triple of {GL, GR, bond_envs}: that specialization is exactly
    // what grouping bought (any coupling inside the cell is on-site once
    // the cell is one supersite), and ungrouped it no longer holds.
    //
    // The per-site automaton is idmrg_build_row's own IdmrgAutomatonRow,
    // used directly with no grouping step: row.flat[(l*right_n+r)*d*d +
    // si*d + so], channels S=0/F=1/pending=2.., and left_n/right_n are the
    // channel counts on this site's two bonds (they may differ, so every
    // loop below takes them from the row rather than assuming one Dw).

    // X[l*D+L] -> out[r*D+R], one site forward. Same conventions as
    // vx_cap_left/vx_cap_right (ket index first, bra second).
    static std::vector<Cplx>
    vms_push_left(std::vector<Cplx> const& X, std::vector<Cplx> const& A,
                   int D, int d, std::vector<Cplx> const& M, bool hasM)
        {
        // T[L,p,r] = sum_l X[l,L] B[l,p,r]
        auto T = hasM ? vx_gemm(true,false,D,d*D,D,X,vx_apply_op_ket(M,A,D,d))
                      : vx_gemm(true,false,D,d*D,D,X,A);
        // out[r,R] = sum_{L,p} T[L,p,r] conj(A[L,p,R])
        std::vector<Cplx> Ac = A;
        for (auto& z : Ac) z = std::conj(z);
        return vx_gemm(true,false,D,D,D*d,T,Ac);
        }

    // Y[r*D+R] -> out[l*D+L], one site backward.
    static std::vector<Cplx>
    vms_push_right(std::vector<Cplx> const& Y, std::vector<Cplx> const& A,
                    int D, int d, std::vector<Cplx> const& M, bool hasM)
        {
        // T[l,p,R] = sum_r B[l,p,r] Y[r,R]
        auto T = hasM ? vx_gemm(false,false,D*d,D,D,vx_apply_op_ket(M,A,D,d),Y)
                      : vx_gemm(false,false,D*d,D,D,A,Y);
        // out[l,L] = sum_{p,R} T[l,p,R] conj(A[L,p,R])
        std::vector<Cplx> Ac = A;
        for (auto& z : Ac) z = std::conj(z);
        return vx_gemm(false,true,D,D,d*D,T,Ac);
        }

    // One site forward for a channel-resolved left environment:
    // G'[b] = sum_a push(G[a], W[a,:,:,b]). Zero automaton slabs are
    // skipped -- the automaton is sparse, and skipping is what keeps the
    // per-site cost proportional to the number of live channels.
    static std::vector<std::vector<Cplx>>
    vms_push_site_left(std::vector<std::vector<Cplx>> const& G,
                        std::vector<Cplx> const& A,
                        IdmrgAutomatonRow const& row, int D)
        {
        int nl = row.left_n, nr = row.right_n, d = row.d;
        std::vector<std::vector<Cplx>> out(nr, std::vector<Cplx>((size_t)D*D,Cplx(0,0)));
        std::vector<Cplx> slab((size_t)d*d);
        for (int a=0;a<nl;++a)
            {
            bool any_a = false;
            for (auto const& z : G[a]) if (z!=Cplx(0,0)) { any_a=true; break; }
            if (!any_a) continue;
            for (int b=0;b<nr;++b)
                {
                bool any_w = false;
                for (int si=0;si<d;++si)
                for (int so=0;so<d;++so)
                    {
                    slab[si*d+so] = row.flat[((size_t)a*nr+b)*d*d + si*d+so];
                    if (slab[si*d+so]!=Cplx(0,0)) any_w = true;
                    }
                if (!any_w) continue;
                auto piece = vms_push_left(G[a],A,D,d,slab,true);
                for (size_t k=0;k<piece.size();++k) out[b][k] += piece[k];
                }
            }
        return out;
        }

    // Mirror: one site backward, G'[a] = sum_b push(G[b], W[a,:,:,b]).
    static std::vector<std::vector<Cplx>>
    vms_push_site_right(std::vector<std::vector<Cplx>> const& G,
                         std::vector<Cplx> const& A,
                         IdmrgAutomatonRow const& row, int D)
        {
        int nl = row.left_n, nr = row.right_n, d = row.d;
        std::vector<std::vector<Cplx>> out(nl, std::vector<Cplx>((size_t)D*D,Cplx(0,0)));
        std::vector<Cplx> slab((size_t)d*d);
        for (int b=0;b<nr;++b)
            {
            bool any_b = false;
            for (auto const& z : G[b]) if (z!=Cplx(0,0)) { any_b=true; break; }
            if (!any_b) continue;
            for (int a=0;a<nl;++a)
                {
                bool any_w = false;
                for (int si=0;si<d;++si)
                for (int so=0;so<d;++so)
                    {
                    slab[si*d+so] = row.flat[((size_t)a*nr+b)*d*d + si*d+so];
                    if (slab[si*d+so]!=Cplx(0,0)) any_w = true;
                    }
                if (!any_w) continue;
                auto piece = vms_push_right(G[b],A,D,d,slab,true);
                for (size_t k=0;k<piece.size();++k) out[a][k] += piece[k];
                }
            }
        return out;
        }

    // The whole cell's plain (operator-free) transfer, as an explicit
    // E4[l,L,r,R] -- built by pushing each of the D^2 basis matrices
    // through the cell.
    //
    // Materializing it costs O(n_uc * D^5 * d) once per outer iteration,
    // where the matrix-free form would be O(D^3) per application. That is
    // a deliberate trade: it lets the two things built on it -- the
    // dominant fixed point and the regularized environment solve -- reuse
    // vx_dominant_*_fixed_point and vx_regularized_solve unchanged, which
    // are the validated single-site routines this backend already trusts,
    // rather than growing matrix-free variants of both. The grouped path
    // already builds a single-site E4 at O(D^4 d) for exactly the same
    // reason, so this stays within this backend's existing design point;
    // if D ever grows past what that supports, both paths need the same
    // matrix-free treatment, not just this one.
    static std::vector<Cplx>
    vms_cell_transfer(std::vector<std::vector<Cplx>> const& A_list,
                       std::vector<IdmrgAutomatonRow> const& rows, int D,
                       bool from_left)
        {
        int n_uc = (int)A_list.size();
        std::vector<Cplx> E((size_t)D*D*D*D,Cplx(0,0));
        std::vector<Cplx> X((size_t)D*D,Cplx(0,0));
        for (int i=0;i<D;++i)
        for (int j=0;j<D;++j)
            {
            std::fill(X.begin(),X.end(),Cplx(0,0));
            X[i*D+j] = Cplx(1,0);
            std::vector<Cplx> Y = X;
            if (from_left)
                for (int n=0;n<n_uc;++n)
                    Y = vms_push_left(Y,A_list[n],D,rows[n].d,{},false);
            else
                for (int n=n_uc-1;n>=0;--n)
                    Y = vms_push_right(Y,A_list[n],D,rows[n].d,{},false);
            for (int r=0;r<D;++r)
            for (int R=0;R<D;++R)
                {
                // from_left: Y[r,R] = sum_{l,L} X[l,L] E[l,L,r,R], so this
                // basis element fills E[i,j,:,:]. from_right: the mirror,
                // E[:,:,i,j] via vx_apply_transfer's own convention.
                if (from_left) E[((i*D+j)*D+r)*D+R] = Y[r*D+R];
                else           E[((r*D+R)*D+i)*D+j] = Y[r*D+R];
                }
            }
        return E;
        }

    // (G, source): the channel-resolved left environment at the cell's left
    // edge for every channel EXCEPT F, plus the F content one cell
    // traversal produces from it.
    //
    // G[S]=I by definition; the pending block is nilpotent (a Hamiltonian
    // term has finite reach, so a partially-applied term must close within
    // a bounded number of sites), so plain iteration reaches it exactly
    // rather than needing a solve. F alone needs the regularized solve --
    // it is the one channel that feeds back into itself (W[F,:,:,F]=I), so
    // summing it is a geometric series over the half-infinite chain.
    static void
    vms_nilpotent_left(std::vector<std::vector<Cplx>> const& AL,
                        std::vector<IdmrgAutomatonRow> const& rows, int D,
                        std::vector<std::vector<Cplx>>& G,
                        std::vector<Cplx>& source)
        {
        int n_uc = (int)AL.size();
        int n0 = rows[0].left_n;
        G.assign(n0, std::vector<Cplx>((size_t)D*D,Cplx(0,0)));
        G[_vms_S] = vx_eye(D);
        auto push_cell = [&](std::vector<std::vector<Cplx>> const& Gin)
            {
            auto cur = Gin;
            for (int n=0;n<n_uc;++n) cur = vms_push_site_left(cur,AL[n],rows[n],D);
            return cur;
            };
        for (int sweep=0; sweep<n0+1; ++sweep)
            {
            auto next = push_cell(G);
            next[_vms_S] = vx_eye(D);
            if ((int)next.size() > _vms_F)
                std::fill(next[_vms_F].begin(),next[_vms_F].end(),Cplx(0,0));
            double diff = 0.0;
            for (size_t a=0;a<next.size() && a<G.size();++a)
            for (size_t k=0;k<next[a].size();++k)
                diff = std::max(diff,std::abs(next[a][k]-G[a][k]));
            G = next;
            if (diff < 1e-14) break;
            }
        source = push_cell(G)[_vms_F];
        }

    // Mirror of vms_nilpotent_left, with S and F swapping roles: on the
    // right it is F that means "nothing applied yet" (G[F]=I) and S that
    // accumulates.
    static void
    vms_nilpotent_right(std::vector<std::vector<Cplx>> const& AR,
                         std::vector<IdmrgAutomatonRow> const& rows, int D,
                         std::vector<std::vector<Cplx>>& G,
                         std::vector<Cplx>& source)
        {
        int n_uc = (int)AR.size();
        int nlast = rows[n_uc-1].right_n;
        G.assign(nlast, std::vector<Cplx>((size_t)D*D,Cplx(0,0)));
        G[_vms_F] = vx_eye(D);
        auto push_cell = [&](std::vector<std::vector<Cplx>> const& Gin)
            {
            auto cur = Gin;
            for (int n=n_uc-1;n>=0;--n) cur = vms_push_site_right(cur,AR[n],rows[n],D);
            return cur;
            };
        for (int sweep=0; sweep<nlast+1; ++sweep)
            {
            auto next = push_cell(G);
            next[_vms_F] = vx_eye(D);
            if ((int)next.size() > _vms_S)
                std::fill(next[_vms_S].begin(),next[_vms_S].end(),Cplx(0,0));
            double diff = 0.0;
            for (size_t a=0;a<next.size() && a<G.size();++a)
            for (size_t k=0;k<next[a].size();++k)
                diff = std::max(diff,std::abs(next[a][k]-G[a][k]));
            G = next;
            if (diff < 1e-14) break;
            }
        source = push_cell(G)[_vms_S];
        }

    // Per-bond channel-resolved environments for the whole cell, and the
    // energy density per unit cell. GL[n] sits immediately LEFT of site n,
    // GR[n] immediately right. Built once at the cell edges and pushed
    // across -- one traversal gives every site's environment, which is the
    // point of the sequential formulation.
    struct VmsEnv
        {
        std::vector<std::vector<std::vector<Cplx>>> GL, GR;
        double e_cell = 0.0;
        };

    // `C_cell` is the state's own bond matrix on the CELL BOUNDARY bond
    // (C[n_uc-1], which by periodicity is both the cell's right and its
    // left edge). The fixed points it names are PREFERRED over the
    // eigensolver's whenever they actually reproduce themselves under the
    // cell transfer map -- see vx_choose_fixed_point for why that ordering
    // rather than the failure-fallback one this used to have. Pass an
    // empty vector to keep the pure eigensolver route (and its error).
    //
    // `warm` holds the solved GL and GR of the last iteration, the starts of
    // this one, and is updated. With warm->rtol > 0 the iteration is loose:
    // it closes with the bond candidates as they are, which only shifts GL
    // and GR by a multiple of the identity (pyitensor/vumps.py's
    // _environments says why), so only e_cell is then an estimate.
    VmsEnv
    vms_environments(std::vector<std::vector<Cplx>> const& AL,
                      std::vector<std::vector<Cplx>> const& AR,
                      std::vector<IdmrgAutomatonRow> const& rows, int D,
                      std::vector<Cplx> const& C_cell = {},
                      VumpsWarm* warm = nullptr) const
        {
        int n_uc = (int)AL.size();
        const bool loose = warm && warm->rtol > 0.0 && !C_cell.empty();
        // The two dominant fixed points are found MATRIX-FREE above
        // ic_dense_eig_max_, by the same restarted Arnoldi the iDMRG
        // correlator path uses. The dense route (vx_dominant_eig) runs a
        // full zgeev on the (D^2,D^2) transfer -- O(D^6), twice per outer
        // iteration, across every rung of the D-ramp -- which is exactly
        // the cost ic_dense_eig_max_'s own comment records as having
        // "dominated an entire iDMRG solve" at chi=24. Measured here on a
        // 3-site TFIM cell before this split: D=16 took 24.5s against the
        // pure-Python backend's 2.0s, i.e. the C++ port was 12x SLOWER
        // than the reference it was meant to accelerate.
        //
        // The push-chain action is defined once, OUTSIDE that branch,
        // because vx_choose_fixed_point needs it to measure a residual on
        // both routes -- it is the cell transfer map, matrix-free, and the
        // dense branch below only differs in how it extracts an
        // eigenvector of the same map.
        VxAction act_r = [&](std::vector<Cplx> const& X)
            {
            auto Y = X;
            for (int m=n_uc-1;m>=0;--m)
                Y = vms_push_right(Y,AL[m],D,rows[m].d,{},false);
            return Y;
            };
        VxAction act_l = [&](std::vector<Cplx> const& X)
            {
            auto Y = X;
            for (int m=0;m<n_uc;++m)
                Y = vms_push_left(Y,AR[m],D,rows[m].d,{},false);
            return Y;
            };
        auto dominant = [&](bool from_left, std::vector<std::vector<Cplx>> const& A,
                             VxAction const& act)
            {
            int n = D*D;
            std::vector<Cplx> vec;
            if (n <= ic_dense_eig_max_)
                {
                auto E = vms_cell_transfer(A,rows,D,from_left);
                auto [v,eta] = from_left ? vx_dominant_left_fixed_point(E,D)
                                          : vx_dominant_right_fixed_point(E,D);
                (void)eta;
                return vx_hermitize(v,D);
                }
            Cplx e0c(0,0), e1c(0,0);
            ic_arnoldi_dominant(act,n,e0c,e1c,vec);
            vx_check_perron_nondegenerate(e0c,e1c,"Chain::vms_environments");
            Cplx tr(0,0);
            for (int i=0;i<D;++i) tr += vec[i*D+i];
            if (std::abs(tr) < 1e-13)
                throw ITError("Chain::vms_environments: dominant fixed point has "
                               "~zero trace -- degenerate/ill-defined normalization");
            for (auto& z : vec) z /= tr;
            return vx_hermitize(vec,D);
            };
        std::vector<Cplx> bond_r, bond_l;
        if (!C_cell.empty()) std::tie(bond_r,bond_l) = vx_bond_fixed_points(C_cell,D);
        auto r_AL = loose ? bond_r : vx_choose_fixed_point(
            act_r,[&]{ return dominant(false,AL,act_r); },bond_r,D);
        auto l_AR = loose ? bond_l : vx_choose_fixed_point(
            act_l,[&]{ return dominant(true,AR,act_l); },bond_l,D);
        // The eigensolver leaves the scale free; these close a normalized
        // state against the other side's exact (identity) fixed point, so
        // their trace must be 1.
        Cplx tr_r(0,0), tr_l(0,0);
        for (int i=0;i<D;++i) { tr_r += r_AL[i*D+i]; tr_l += l_AR[i*D+i]; }
        if (std::abs(tr_r)>1e-300) for (auto& z : r_AL) z /= tr_r;
        if (std::abs(tr_l)>1e-300) for (auto& z : l_AR) z /= tr_l;

        std::vector<std::vector<Cplx>> GL0, GRlast;
        std::vector<Cplx> src_l, src_r;
        vms_nilpotent_left(AL,rows,D,GL0,src_l);
        vms_nilpotent_right(AR,rows,D,GRlast,src_r);

        // trace(conj(r_AL) @ source_l), NOT an elementwise sum -- the
        // transpose in the second factor is the whole difference between
        // the two, and getting it wrong leaves the STATE correct (vev and
        // correlators still match to 1e-9) while the reported energy is
        // silently off, which is exactly how this was caught. Uses the
        // same helper the grouped path does so the two cannot diverge.
        double e_L = vx_trace_conjA_X(r_AL,src_l,D).real();
        double e_R = vx_trace_conjA_X(l_AR,src_r,D).real();

        // GL[F] / GR[S]: the same regularized (I - T_cell + P) solve the
        // grouped path does, with the single-site transfer replaced by the
        // whole cell's. Each side is regularized against ITS OWN energy --
        // never a shared average, which vumps_solve_left_environment's own
        // Python counterpart documents as a confirmed period-2 limit cycle.
        std::vector<Cplx> I = vx_eye(D);
        std::vector<Cplx> rhs_l((size_t)D*D), rhs_r((size_t)D*D);
        for (int k=0;k<D*D;++k)
            {
            rhs_l[k] = src_l[k] - e_L*I[k];
            rhs_r[k] = src_r[k] - e_R*I[k];
            }
        // (I - T_cell + P)[G] = source - e*I, with P[X] = I*trace(conj(fp)@X).
        // Matrix-free above vms_dense_solve_max_: the action is a cell
        // traversal (O(n_uc D^3 d)), where the dense route needs D^2 of
        // those just to BUILD the matrix plus an O(D^6) LU on top.
        auto make_reg = [&](std::vector<std::vector<Cplx>> const& A, bool from_left,
                             std::vector<Cplx> const& fp)
            {
            return [&,from_left](std::vector<Cplx> const& x)
                {
                auto Tx = x;
                if (from_left)
                    for (int m=0;m<n_uc;++m)
                        Tx = vms_push_left(Tx,A[m],D,rows[m].d,{},false);
                else
                    for (int m=n_uc-1;m>=0;--m)
                        Tx = vms_push_right(Tx,A[m],D,rows[m].d,{},false);
                std::vector<Cplx> out((size_t)D*D);
                Cplx sc = vx_trace_conjA_X(fp,x,D);
                for (int k=0;k<D*D;++k) out[k] = x[k] - Tx[k] + I[k]*sc;
                return out;
                };
            };
        auto solve_reg = [&](std::vector<std::vector<Cplx>> const& A, bool from_left,
                              std::vector<Cplx> const& fp,
                              std::vector<Cplx> const& rhs,
                              std::vector<Cplx> const& x0)
            {
            auto act = make_reg(A,from_left,fp);
            if (D*D > (loose ? vx_dense_eig_max_ : vms_dense_solve_max_))
                {
                bool ok=false;
                auto sol = vx_bicgstab_from(act,rhs,x0,D*D,
                                            loose ? warm->rtol : 1e-12,20*D*D,ok);
                if (ok) return sol;
                // Fall through to the dense path rather than trust a
                // non-converged iterate -- never less robust than before.
                }
            auto Mat = vx_build_linear_map(D,act);
            return vx_solve(Mat,D*D,rhs);
            };
        const std::vector<Cplx> none;
        GL0[_vms_F] = solve_reg(AL,true,r_AL,rhs_l,warm ? warm->GL : none);
        GRlast[_vms_S] = solve_reg(AR,false,l_AR,rhs_r,warm ? warm->GR : none);
        if (warm) { warm->GL = GL0[_vms_F]; warm->GR = GRlast[_vms_S]; }

        VmsEnv env;
        env.GL.resize(n_uc);
        env.GR.resize(n_uc);
        env.GL[0] = GL0;
        for (int n=0;n+1<n_uc;++n)
            env.GL[n+1] = vms_push_site_left(env.GL[n],AL[n],rows[n],D);
        env.GR[n_uc-1] = GRlast;
        for (int n=n_uc-1;n>0;--n)
            env.GR[n-1] = vms_push_site_right(env.GR[n],AR[n],rows[n],D);
        env.e_cell = 0.5*(e_L+e_R);
        return env;
        }

    // H_AC[n] applied to X (D,d,D):
    //   Y[L,o,R] = sum GL[a][l,L] X[l,i,r] W[a,i,o,b] GR[b][r,R]
    // -- every term (on-site, the two half-open bond terms, the
    // accumulated background on either side) in one contraction, because
    // the environments are channel-resolved.
    static std::vector<Cplx>
    vms_h_ac_action(std::vector<Cplx> const& X,
                     std::vector<std::vector<Cplx>> const& GLn,
                     std::vector<std::vector<Cplx>> const& GRn,
                     IdmrgAutomatonRow const& row, int D)
        {
        int nl = row.left_n, nr = row.right_n, d = row.d;
        std::vector<Cplx> Y((size_t)D*d*D,Cplx(0,0));
        std::vector<Cplx> slab((size_t)d*d);
        for (int a=0;a<nl;++a)
            {
            bool any_a = false;
            for (auto const& z : GLn[a]) if (z!=Cplx(0,0)) { any_a=true; break; }
            if (!any_a) continue;
            // XL[L,(i,r)] = sum_l GL[a][l,L] X[l,(i,r)], i.e. GL[a]^T @ X
            // with X read as a (D, d*D) matrix -- its own flat layout
            // already IS that, so no data movement beyond the transpose.
            std::vector<Cplx> GLt((size_t)D*D);
            for (int l=0;l<D;++l)
            for (int Lb=0;Lb<D;++Lb)
                GLt[Lb*D+l] = GLn[a][l*D+Lb];
            auto XL = vx_matmul(GLt,D,D,X,D,d*D);
            for (int b=0;b<nr;++b)
                {
                bool any_b = false;
                for (auto const& z : GRn[b]) if (z!=Cplx(0,0)) { any_b=true; break; }
                if (!any_b) continue;
                bool any_w = false;
                for (int si=0;si<d;++si)
                for (int so=0;so<d;++so)
                    {
                    slab[si*d+so] = row.flat[((size_t)a*nr+b)*d*d + si*d+so];
                    if (slab[si*d+so]!=Cplx(0,0)) any_w = true;
                    }
                if (!any_w) continue;
                auto XLW = vx_apply_op_ket(slab,XL,D,d);
                auto term = vx_cap_right(XLW,D,d,GRn[b]);
                for (size_t k=0;k<Y.size();++k) Y[k] += term[k];
                }
            }
        return Y;
        }

    // H_C[n] applied to the bond matrix C (D,D):
    //   Y[L,R] = sum_a GL[a][l,L] C[l,r] GR[a][r,R]
    // -- the zero-site effective Hamiltonian, a plain sum of outer
    // products because the same channel closes on both sides.
    static std::vector<Cplx>
    vms_h_c_action(std::vector<Cplx> const& C,
                    std::vector<std::vector<Cplx>> const& GL_bond,
                    std::vector<std::vector<Cplx>> const& GR_n, int D)
        {
        int nch = (int)std::min(GL_bond.size(),GR_n.size());
        std::vector<Cplx> Y((size_t)D*D,Cplx(0,0));
        for (int a=0;a<nch;++a)
            {
            bool any_l=false, any_r=false;
            for (auto const& z : GL_bond[a]) if (z!=Cplx(0,0)) { any_l=true; break; }
            if (!any_l) continue;
            for (auto const& z : GR_n[a]) if (z!=Cplx(0,0)) { any_r=true; break; }
            if (!any_r) continue;
            // Y += GL[a]^T C GR[a], as TWO matrix products rather than one
            // four-deep loop: the naive form is O(D^4) per channel and was
            // measured to dominate the whole solve (D=16 took 24s against
            // the pure-Python backend's 2s until this was staged).
            std::vector<Cplx> GLt((size_t)D*D);
            for (int l=0;l<D;++l)
            for (int Lb=0;Lb<D;++Lb)
                GLt[Lb*D+l] = GL_bond[a][l*D+Lb];
            auto T = vx_matmul(GLt,D,D,C,D,D);
            auto term = vx_matmul(T,D,D,GR_n[a],D,D);
            for (size_t k=0;k<Y.size();++k) Y[k] += term[k];
            }
        return Y;
        }

    // New (AL,AR) for ONE site from its AC and the bond matrices on either
    // side. Unlike the grouped single-site case -- where one C sits on both
    // sides of the only site, so the same polar factor serves twice -- the
    // two bonds are different matrices here, and reusing one for both
    // silently gauges the state wrong.
    static std::pair<std::vector<Cplx>,std::vector<Cplx>>
    vms_update_AL_AR(std::vector<Cplx> const& AC, int D, int d,
                      std::vector<Cplx> const& C_left,
                      std::vector<Cplx> const& C_right)
        {
        auto [U1,Vt1] = vx_economy_svd(AC,D*d,D);
        auto U_l = vx_matmul(U1,D*d,D,Vt1,D,D);
        auto [Ucr,Vtcr] = vx_economy_svd(C_right,D,D);
        auto U_cr = vx_matmul(Ucr,D,D,Vtcr,D,D);
        auto AL_new = vx_matmul(U_l,D*d,D,vx_dagger(U_cr,D,D),D,D);

        auto [U2,Vt2] = vx_economy_svd(AC,D,d*D);
        auto U_r = vx_matmul(U2,D,D,Vt2,D,d*D);
        auto [Ucl,Vtcl] = vx_economy_svd(C_left,D,D);
        auto U_cl = vx_matmul(Ucl,D,D,Vtcl,D,D);
        auto AR_new = vx_matmul(vx_dagger(U_cl,D,D),D,D,U_r,D,d*D);
        return {AL_new,AR_new};
        }

    // One sequential multi-site VUMPS attempt: build the environments once
    // for the whole cell, then sweep it solving H_AC[n] at every site and
    // H_C[n] at every bond, updating (AL[n],AR[n]) from the results.
    struct VmsRun
        {
        std::vector<std::vector<Cplx>> AL, AR, C, AC;
        VmsEnv env;
        double e_cell = 0.0, mismatch = 0.0;
        bool converged = false;
        int niter = 0;
        };

    // The ramp's warm start for the SEQUENTIAL solver: the previous rung's
    // converged (AL,AR) re-embedded at the new bond dimension, one site at
    // a time -- the per-site analogue of vumps_grow_init, which is exactly
    // what the grouped driver already does, and the C++ counterpart of
    // pyitensor/vumps_ms.py's own grow_initial_state.
    //
    // This is not a mere convergence-speed nicety here, the way it reads in
    // the grouped driver. Without it every rung of the ramp started from
    // pure noise (the old `reuse` test compared the PREVIOUS rung's tensor
    // size against the NEW D, so it could never hold across a ramp step and
    // the ramp was decorative), and on any model whose exact state needs
    // fewer than D directions -- a polarized chain, an exactly-D=1 product
    // state -- a random start at redundant D converges to "the exact state
    // (x) decoupled junk". Its transfer matrix then has a genuinely
    // degenerate dominant eigenvalue and vx_dominant_*_fixed_point rejects
    // it, so the whole run failed with "every attempt at D=... failed"
    // where the grouped path on the identical model returned the exact
    // energy at every D. Confirmed directly: a field-polarized reach-2
    // chain (tests/test_infinite_long_range.py) answered -1.825 at D=1 and
    // raised at D=2 and D=4, while itensor_version="python" and the grouped
    // C++ path both answered -1.825 throughout. Embedding the converged
    // smaller-D solution keeps the redundant directions at noise amplitude
    // instead, which is a well-defined single fixed point.
    static std::vector<VumpsInit>
    vms_grow_init(int D, int D_old, std::vector<IdmrgAutomatonRow> const& rows,
                   std::vector<std::vector<Cplx>> const& AL_old,
                   std::vector<std::vector<Cplx>> const& AR_old,
                   std::mt19937_64& rng)
        {
        int n_uc = (int)rows.size();
        std::vector<VumpsInit> out;
        out.reserve(n_uc);
        for (int n=0;n<n_uc;++n)
            out.push_back(vumps_grow_init(D,rows[n].d,D_old,AL_old[n],AR_old[n],rng));
        return out;
        }

    VmsRun
    vms_single_run(std::vector<IdmrgAutomatonRow> const& rows, int D,
                    double tol, int maxiter, int niter_lanczos,
                    VmsRun const* init, std::mt19937_64& rng,
                    double hunit=1.0) const
        {
        int n_uc = (int)rows.size();
        std::vector<std::vector<Cplx>> AL(n_uc), AR(n_uc), C(n_uc), AC(n_uc);
        if (init)
            { AL = init->AL; AR = init->AR; C = init->C; }
        else
            for (int n=0;n<n_uc;++n)
                {
                auto st = vumps_random_init(D,rows[n].d,rng);
                AL[n] = st.AL; AR[n] = st.AR; C[n] = st.C;
                }
        for (int n=0;n<n_uc;++n)
            AC[n] = vumps_compose_AL_C(AL[n],C[n],D,rows[n].d);

        bool converged = false;
        double mismatch = 0.0;
        int it = 0;
        VmsEnv env;
        // the inner solves follow the mismatch, GL and GR start from the last
        VumpsInnerTolerance inner(tol,maxiter);
        VumpsStall stall;
        VumpsWarm warm;
        for (it=0; it<maxiter; ++it)
            {
            warm.rtol = inner.rtol;
            env = vms_environments(AL,AR,rows,D,C[n_uc-1],&warm);
            std::vector<std::vector<Cplx>> AC_new(n_uc), C_new(n_uc);
            for (int n=0;n<n_uc;++n)
                {
                int d = rows[n].d;
                auto act_ac = [&](std::vector<Cplx> const& X)
                    { return vms_h_ac_action(X,env.GL[n],env.GR[n],rows[n],D); };
                // residual_tol rather than the default eigenVALUE test:
                // the convergence criterion below is a norm difference
                // between independently-solved eigenVECTORS, whose
                // accuracy the eigenvalue test caps at ~sqrt(tol). Same
                // tol/10 as pyitensor/vumps_ms.py's own solves, relative to
                // the Hamiltonian's unit (see vx_lanczos_ground_state's
                // `scale`).
                AC_new[n] = vx_lanczos_ground_state(act_ac,AC[n],D*d*D,
                                                     niter_lanczos,1e-12,
                                                     inner.lanczos,hunit).second;
                vx_align_phase(AC[n],AC_new[n]);
                // H_C[n] lives on the bond to the RIGHT of site n: its left
                // environment is the one left of site n+1, its right one is
                // GR[n].
                auto GL_bond = (n+1<n_uc) ? env.GL[n+1]
                    : vms_push_site_left(env.GL[n],AL[n],rows[n],D);
                auto act_c = [&](std::vector<Cplx> const& X)
                    { return vms_h_c_action(X,GL_bond,env.GR[n],D); };
                C_new[n] = vx_lanczos_ground_state(act_c,C[n],D*D,
                                                    niter_lanczos,1e-12,
                                                    inner.lanczos,hunit).second;
                vx_align_phase(C[n],C_new[n]);
                }
            mismatch = 0.0;
            for (int n=0;n<n_uc;++n)
                mismatch = std::max(mismatch,
                    vumps_gauge_mismatch(AC_new[n],C_new[n],AL[n],AR[n],D,rows[n].d,
                                         &C_new[(n-1+n_uc)%n_uc]));
            AC = AC_new; C = C_new;
            auto AL_old = AL, AR_old = AR;
            for (int n=0;n<n_uc;++n)
                {
                auto [alnew,arnew] = vms_update_AL_AR(
                    AC[n],D,rows[n].d,C[(n-1+n_uc)%n_uc],C[n]);
                AL[n] = alnew; AR[n] = arnew;
                }
            if (inner.update(mismatch)) { converged = true; break; }
            if (it<maxiter-1)
                vumps_accelerate(stall,mismatch,D,AL_old,AR_old,AL,AR,C);
            }

        // Refresh against the FINAL AL/AR -- what was built above reflects
        // this iteration's INPUT tensors, one update behind what is being
        // returned. Same reason the grouped single run does this.
        warm.rtol = -1.0;
        env = vms_environments(AL,AR,rows,D,C[n_uc-1],&warm);
        VmsRun out;
        out.AL=AL; out.AR=AR; out.C=C; out.AC=AC; out.env=env;
        out.e_cell=env.e_cell; out.mismatch=mismatch; out.converged=converged;
        out.niter=std::min(it+1,maxiter);
        return out;
        }

    // Sequential multi-site VUMPS with the same restart/D-ramp discipline
    // the grouped driver uses, for the same measured reason (a pure random
    // start at large D lands in a bad basin often enough to matter).
    VmsRun
    vms_ground_state(std::vector<IdmrgAutomatonRow> const& rows, int D,
                      double tol, int maxiter, int niter_lanczos,
                      int nrestarts, std::mt19937_64& rng,
                      double hunit=1.0) const
        {
        std::vector<int> ramp;
        for (int d_cur=1; d_cur<D; d_cur*=2) ramp.push_back(d_cur);
        ramp.push_back(D);

        VmsRun best; bool have_best=false;
        VmsRun prev; bool have_prev=false; int prev_D=0;

        // One attempt at D_cur, warm-started from `init` when given.
        // Returns false if it threw (a failed fixed point, say) -- a
        // single failed attempt is not fatal while another one at the
        // same rung can still succeed.
        auto try_attempt = [&](int D_cur, int attempt, VmsRun const* init,
                                VumpsRung& rung, VmsRun& local, bool& have_local)
            {
            try
                {
                auto r = vms_single_run(rows,D_cur,rung.tol,rung.maxiter,niter_lanczos,
                                         init,rng,hunit);
                if (verbose_)
                    println("vumps_ms D=",D_cur," attempt=",attempt,": e_cell=",
                            r.e_cell," converged=",r.converged);
                rung.done.push_back({r.e_cell,r.converged});
                if (!have_local || rung.better(r,local)) { local=r; have_local=true; }
                return true;
                }
            catch (ITError const& e)
                {
                if (verbose_)
                    println("vumps_ms D=",D_cur," attempt=",attempt,
                            ": failed (",e.what(),")");
                return false;
                }
            };

        // A VmsRun carrying only (AL,AR,C), which is all vms_single_run
        // reads out of its `init`.
        auto init_from = [&](std::vector<VumpsInit> const& per_site)
            {
            VmsRun st;
            for (auto const& v : per_site)
                { st.AL.push_back(v.AL); st.AR.push_back(v.AR); st.C.push_back(v.C); }
            return st;
            };

        for (int D_cur : ramp)
            {
            VumpsRung rung(D_cur,D_cur==D,nrestarts,tol,maxiter,hunit);
            int n_here = rung.nstart;
            VmsRun local; bool have_local=false;
            for (int attempt=0; attempt<n_here && !rung.settled(); ++attempt)
                {
                // Attempt 0 of every rung after the first grows the
                // previous rung's converged tensors into the new bond
                // dimension; see vms_grow_init for why a purely random
                // start here does not merely converge more slowly but
                // fails outright at redundant D.
                bool warm = (attempt==0 && have_prev);
                VmsRun start;
                if (warm)
                    start = init_from(vms_grow_init(D_cur,prev_D,rows,
                                                     prev.AL,prev.AR,rng));
                try_attempt(D_cur,attempt,warm ? &start : nullptr,rung,local,have_local);
                }
            // a smaller rung gives only a start: go on without it
            if (!have_local && D_cur!=D) continue;
            if (!have_local)
                throw ITError("Chain::vms_ground_state: every attempt at D="+
                               std::to_string(D_cur)+" failed -- try increasing "
                               "nrestarts");

            // The safety net pyitensor/vumps_ms.py's own driver has and
            // this one did not: a larger bond dimension can only lower a
            // variational energy, so a rung that lands ABOVE the best
            // smaller-D energy has landed in a bad basin, and the fix is
            // more attempts rather than accepting it. The extra budget is
            // spent only when that happens, so a healthy ramp costs
            // nothing. The margin is in the Hamiltonian's unit below unit
            // scale, as on the grouped driver.
            double margin = 1e-6*std::min(1.0,hunit);
            if (have_best && local.e_cell > best.e_cell + margin)
                {
                for (int extra=0; extra<2*nrestarts; ++extra)
                    {
                    if (local.e_cell <= best.e_cell + margin) break;
                    VmsRun start = init_from(vms_grow_init(D_cur,prev_D,rows,
                                                            prev.AL,prev.AR,rng));
                    try_attempt(D_cur,n_here+extra,&start,rung,local,have_local);
                    }
                }

            prev = local; have_prev = true; prev_D = D_cur;
            // `best` tracks the lowest energy seen so far (the reference
            // the check above compares against), while the RETURNED state
            // is this rung's own -- the ramp's last rung is at the
            // requested D, and returning a smaller-D state instead would
            // silently answer at the wrong bond dimension.
            if (!have_best || local.e_cell < best.e_cell) { best = local; have_best = true; }
            }
        if (!have_best)
            throw ITError("Chain::vms_ground_state: no attempt succeeded");
        return prev;
        }

    // Groups n_uc per-sublattice dense automaton rows (idmrg_build_row's
    // own IdmrgAutomatonRow, S=0/F=1/pending=2.. channel convention) into
    // one single-supersite dense automaton W (Dw,Dw,d_g,d_g) -- C++
    // analogue of pyitensor/vumps.py's own _group_automaton
    // (np.einsum('Labm,mcdR->LacbdR',W,Wp) then reshape merging (a,c) and
    // (b,d)). row[p].flat's own (left,right,phys_in,phys_out) layout
    // differs from W's own (chan_l,chan_r,phys_in,phys_out) layout used
    // here -- both are internal-only conventions, chosen independently
    // for convenience; only W's own layout (defined by this function) is
    // used by every other vumps_*/vx_* helper below.
    void
    vumps_group_automaton(std::vector<IdmrgAutomatonRow> const& rows, int n_uc,
                           int& Dw, int& d_g, std::vector<Cplx>& W) const
        {
        if (n_uc==1)
            {
            Dw = rows[0].left_n; d_g = rows[0].d;
            if (rows[0].right_n != Dw)
                throw std::runtime_error("Chain::vumps_ground_state: internal error -- n_uc=1 automaton's "
                      "own left/right channel counts differ");
            W.assign((size_t)Dw*Dw*d_g*d_g,Cplx(0,0));
            for (int l=0;l<Dw;++l)
            for (int r=0;r<Dw;++r)
            for (int si=0;si<d_g;++si)
            for (int so=0;so<d_g;++so)
                W[((l*Dw+r)*d_g+si)*d_g+so] =
                    rows[0].flat[((size_t)l*rows[0].right_n+r)*d_g*d_g + si*d_g+so];
            return;
            }
        // one site after another: cur holds the first p sites as one
        IdmrgAutomatonRow cur = rows[0];
        for (int p=1;p<n_uc;++p)
            {
            auto const& next = rows[p];
            if (next.left_n != cur.right_n)
                throw std::runtime_error("Chain::vumps_ground_state: internal error -- grouped automaton's "
                      "channel counts are inconsistent");
            int Dl = cur.left_n, Dm = cur.right_n, Dr = next.right_n;
            int d0 = cur.d, d1 = next.d, dg = d0*d1;
            std::vector<Cplx> flat((size_t)Dl*Dr*dg*dg,Cplx(0,0));
            for (int l=0;l<Dl;++l)
            for (int m=0;m<Dm;++m)
            for (int si0=0;si0<d0;++si0)
            for (int so0=0;so0<d0;++so0)
                {
                Cplx a = cur.flat[((size_t)l*Dm+m)*d0*d0+si0*d0+so0];
                if (a==Cplx(0,0)) continue;
                for (int r=0;r<Dr;++r)
                for (int si1=0;si1<d1;++si1)
                for (int so1=0;so1<d1;++so1)
                    flat[((size_t)l*Dr+r)*dg*dg + (si0*d1+si1)*(size_t)dg+so0*d1+so1] +=
                        a*next.flat[((size_t)m*Dr+r)*d1*d1+si1*d1+so1];
                }
            cur.right_n = Dr; cur.d = dg; cur.flat = std::move(flat);
            }
        if (cur.left_n != cur.right_n)
            throw std::runtime_error("Chain::vumps_ground_state: internal error -- grouped automaton's "
                  "wraparound channel counts are inconsistent");
        Dw = cur.left_n; d_g = cur.d;
        W = std::move(cur.flat);
        }

    // False if a grouped automaton has any nonzero transition directly
    // connecting two distinct pending channels -- the signature of a bond
    // with reach>1 supersite -- C++ analogue of pyitensor
    // idmrg_excitations.is_reach_one. vumps_ground_state uses this to
    // DISPATCH (the sequential multi-site solver below keeps full
    // channel-resolved environments and so handles any finite reach; the
    // grouped reach-1 specialization does not), mirroring
    // vumps.vumps_ground_state on the "python" side.
    static bool
    vumps_is_reach_one(std::vector<Cplx> const& W, int Dw, int d_g)
        {
        for (int p=2;p<Dw;++p)
        for (int q=2;q<Dw;++q)
            for (int si=0;si<d_g;++si)
            for (int so=0;so<d_g;++so)
                if (std::abs(W[((p*Dw+q)*d_g+si)*d_g+so]) > 1e-12)
                    return false;
        return true;
        }

    // W[S,:,:,F] -- the direct onsite Hamiltonian content, all-zero if
    // there is none -- C++ analogue of pyitensor idmrg_excitations._onsite_matrix.
    static std::vector<Cplx>
    vumps_onsite_matrix(std::vector<Cplx> const& W, int Dw, int d_g)
        {
        std::vector<Cplx> h1((size_t)d_g*d_g);
        for (int si=0;si<d_g;++si)
        for (int so=0;so<d_g;++so)
            h1[si*d_g+so] = W[((0*Dw+1)*d_g+si)*d_g+so];
        return h1;
        }

    // [(mat_a=W[S,:,:,p], mat_b=W[p,:,:,F])] for every pending channel p
    // -- C++ analogue of pyitensor idmrg_excitations._pending_channels.
    static std::vector<PendingChan>
    vumps_pending_channels(std::vector<Cplx> const& W, int Dw, int d_g)
        {
        std::vector<PendingChan> out;
        for (int p=2;p<Dw;++p)
            {
            PendingChan pc;
            pc.mat_a.assign((size_t)d_g*d_g,Cplx(0,0));
            pc.mat_b.assign((size_t)d_g*d_g,Cplx(0,0));
            for (int si=0;si<d_g;++si)
            for (int so=0;so<d_g;++so)
                {
                pc.mat_a[si*d_g+so] = W[((0*Dw+p)*d_g+si)*d_g+so];
                pc.mat_b[si*d_g+so] = W[((p*Dw+1)*d_g+si)*d_g+so];
                }
            out.push_back(std::move(pc));
            }
        return out;
        }

    // == apply_mpo / imps_sum private helpers (Chain::vumps_apply_mpo,
    // Chain::vumps_imps_sum, Chain::vumps_load_uniform_state, all public,
    // further below) -- C++ analogues of pyitensor/idmrg.py's own
    // _psd_sqrt_factor/_canonicalize_periodic and pyitensor/vumps.py's own
    // _complete_mixed_gauge/apply_mpo/imps_sum. _canonicalize_periodic is
    // specialized here to the trivial n_uc=1 periodic chain (no
    // per-sublattice propagation step needed) -- VUMPS's own apply_mpo/
    // imps_sum always reduce to exactly this n_uc=1 case even when the
    // ORIGINAL n_uc is 2, since VUMPS groups everything into one
    // grouped supersite up front (see pyitensor/vumps.py's own apply_mpo/
    // imps_sum module comments, and vumps_group_automaton's own doc
    // comment above, for why).

    // (D,D) transpose -- pyitensor's own A.T.
    static std::vector<Cplx>
    vx_transpose_square(std::vector<Cplx> const& A, int D)
        {
        std::vector<Cplx> B((size_t)D*D);
        for (int i=0;i<D;++i)
        for (int j=0;j<D;++j)
            B[j*D+i] = A[i*D+j];
        return B;
        }

    // Economy SVD that also returns the singular values (descending, as
    // LAPACK's zgesvd already produces them) -- vx_economy_svd's own
    // existing callers never needed `s`; the canonicalization below does,
    // to truncate.
    static void
    vx_economy_svd_full(std::vector<Cplx> const& A_row, int m, int n,
                         std::vector<Cplx>& U_row, std::vector<double>& s,
                         std::vector<Cplx>& Vt_row)
        {
        int k = std::min(m,n);
        std::vector<Cplx> Acol((size_t)m*n);
        for (int i=0;i<m;++i)
        for (int j=0;j<n;++j)
            Acol[i+(size_t)j*m] = A_row[i*n+j];
        std::vector<LAPACK_REAL> sv(k);
        std::vector<Cplx> Ucol((size_t)m*k), Vtcol((size_t)k*n);
        char jobz = 'S';
        LAPACK_INT mm=m, nn=n, info=0;
        zgesvd_wrapper(&jobz,&mm,&nn,Acol.data(),sv.data(),Ucol.data(),Vtcol.data(),&info);
        if (info!=0)
            throw ITError("Chain::vumps: zgesvd_wrapper failed (info="+std::to_string(info)+")");
        U_row.assign((size_t)m*k,Cplx(0,0));
        Vt_row.assign((size_t)k*n,Cplx(0,0));
        for (int i=0;i<m;++i) for (int j=0;j<k;++j) U_row[i*k+j] = Ucol[i+(size_t)j*m];
        for (int i=0;i<k;++i) for (int j=0;j<n;++j) Vt_row[i*n+j] = Vtcol[i+(size_t)j*k];
        s.assign(sv.begin(),sv.end());
        }

    // Mirrors pyitensor/svd.py's own _truncate: s descending, normalized
    // weights p=s^2/sum(s^2), drop the smallest first, stopping once
    // either mindim is reached or dropping the next would exceed `cutoff`
    // of discarded weight -- except maxdim (if >0) is a hard cap enforced
    // regardless of cutoff. maxdim<=0 means "no cap" (Python's maxdim=None).
    static int
    vx_truncate(std::vector<double> const& s, double cutoff, int maxdim, int mindim=1)
        {
        int n = (int)s.size();
        std::vector<double> p(n);
        double total = 0.0;
        for (int i=0;i<n;++i) { p[i] = s[i]*s[i]; total += p[i]; }
        if (total <= 0.0) return std::max(1,mindim);
        for (auto & v : p) v /= total;
        int keep = n;
        double discarded = 0.0;
        while (keep > mindim)
            {
            bool over_maxdim = maxdim>0 && keep>maxdim;
            if (!over_maxdim && discarded + p[keep-1] > cutoff) break;
            discarded += p[keep-1];
            keep -= 1;
            }
        return keep;
        }

    // Hermitian eigendecomposition, ALL eigenpairs (ascending eigenvalues;
    // eigenvectors as columns of `evecs_col`, itself kept COLUMN-major --
    // i.e. evecs_col[i+k*n] is the i-th component of the k-th eigenvector,
    // matching zheev_wrapper's own raw LAPACK output layout directly, no
    // transpose needed) -- generalizes vx_hermitian_ground_state (which
    // only keeps the lowest eigenpair) for the psd-sqrt-factor/
    // complete-mixed-gauge helpers below, both of which need the FULL
    // spectrum.
    static void
    vx_hermitian_eig_full(std::vector<Cplx> const& H_row, int n,
                           std::vector<double>& evals, std::vector<Cplx>& evecs_col)
        {
        evecs_col.assign((size_t)n*n,Cplx(0,0));
        for (int i=0;i<n;++i)
        for (int j=0;j<n;++j)
            evecs_col[i+(size_t)j*n] = H_row[i*n+j];
        std::vector<LAPACK_REAL> d(n);
        auto info = zheev_wrapper(n,evecs_col.data(),d.data());
        if (info!=0)
            throw ITError("Chain::vumps: zheev_wrapper failed (info="+std::to_string(info)+")");
        evals.assign(d.begin(),d.end());
        }

    // X (keep x D row-major) such that rho ~= X^H X -- Hermitized square
    // root via full eigh, dropping eigenvalues at or below `rel_floor`
    // times the largest one (covers both clipping small-negative noise and
    // dropping small-but-positive/ill-conditioned directions) -- C++
    // analogue of pyitensor/idmrg.py's own _psd_sqrt_factor. `keep` (X's
    // own row count) is returned via the out-param.
    static std::vector<Cplx>
    vx_psd_sqrt_factor(std::vector<Cplx> const& rho, int D, int& keep, double rel_floor=1e-12)
        {
        auto herm = vx_hermitize(rho,D);
        std::vector<double> evals; std::vector<Cplx> evecs_col;
        vx_hermitian_eig_full(herm,D,evals,evecs_col);
        double top = evals.empty() ? 0.0 : evals.back();
        double floor = top > 0.0 ? rel_floor*top : 0.0;
        int start = 0;
        while (start<D && evals[start] <= std::max(floor,0.0)) ++start;
        keep = D - start;
        std::vector<Cplx> X((size_t)keep*D,Cplx(0,0));
        for (int k=0;k<keep;++k)
            {
            int idx = start+k;
            double sroot = std::sqrt(std::max(evals[idx],0.0));
            for (int i=0;i<D;++i)
                X[k*D+i] = sroot*std::conj(evecs_col[i+(size_t)idx*D]);
            }
        return X;
        }

    // Result of vx_canonicalize_n1 -- the n_uc=1-specialized C++ analogue
    // of pyitensor/idmrg.py's own _canonicalize_periodic (see this
    // section's own top comment for why n_uc=1 is the only case VUMPS's
    // own apply_mpo/imps_sum ever need).
    struct CanonResult { std::vector<Cplx> AL; int D; Cplx eta; };

    // B: raw (generally non-canonical) (D_in,d_g,D_in) periodic tensor
    // (already noPrime()d/physical-leg-resolved by the caller) -- the
    // trivial n_uc=1 case of pyitensor idmrg._canonicalize_periodic: factor
    // the dominant left/right transfer-matrix fixed points
    // rho_L_before=X^H X, rho_R_before=Y Y^H (vx_psd_sqrt_factor), SVD
    // M=X@Y=U S Vh, truncate (vx_truncate), and build the asymmetric gauge
    // G_left=U^H X (no S factor), G_right=Y Vh^H S^-1 (the full inverse) --
    // see pyitensor/idmrg.py's own _canonicalize_periodic docstring for the
    // full derivation of why this asymmetric split, rather than a symmetric
    // S^-1/2 one, is what reproduces a plain left-canonical tensor (no
    // separate bond-weight layer) directly.
    static CanonResult
    vx_canonicalize_n1(std::vector<Cplx> const& B, int D_in, int d_g,
                        double cutoff, int maxdim)
        {
        auto E = vx_op_transfer_matrix(B,D_in,d_g,B,false,{});
        auto [rho_R, eta_R] = vx_dominant_right_fixed_point(E,D_in);
        auto [rho_L, eta_L] = vx_dominant_left_fixed_point(E,D_in);
        if (std::abs(eta_L-eta_R) > 1e-6*std::max(1.0,std::abs(eta_R)))
            throw ITError("Chain::vumps: apply_mpo/imps_sum canonicalization -- dominant "
                           "left/right transfer eigenvalues disagree -- indicates a "
                           "near-degenerate transfer spectrum (e.g. summing two "
                           "ordinary, equally-normalized VUMPS ground states -- see "
                           "pyitensor/vumps.py's own imps_sum docstring)");
        // n_uc=1: pyitensor's own _all_left_fixed_points per-cut
        // renormalization is the identity here (scales=[1]), so its own
        // rho_L_before=(rho_L*scales[0]).T reduces to a plain transpose.
        auto rho_L_before = vx_transpose_square(rho_L,D_in);

        int kx=0, ky=0;
        auto X = vx_psd_sqrt_factor(rho_L_before,D_in,kx);       // (kx,D_in)
        auto Ydag = vx_psd_sqrt_factor(rho_R,D_in,ky);           // (ky,D_in) == Y^H
        auto Y = vx_dagger(Ydag,ky,D_in);                        // (D_in,ky)

        auto M = vx_matmul(X,kx,D_in,Y,D_in,ky);                 // (kx,ky)
        std::vector<Cplx> Usvd, Vt; std::vector<double> s;
        vx_economy_svd_full(M,kx,ky,Usvd,s,Vt);
        int r = (int)s.size();
        int keep = vx_truncate(s,cutoff,maxdim,1);

        std::vector<Cplx> Uk((size_t)kx*keep), Vtk((size_t)keep*ky);
        for (int i=0;i<kx;++i) for (int j=0;j<keep;++j) Uk[i*keep+j] = Usvd[i*r+j];
        for (int i=0;i<keep;++i) for (int j=0;j<ky;++j) Vtk[i*ky+j] = Vt[i*ky+j];

        auto Udag = vx_dagger(Uk,kx,keep);                       // (keep,kx)
        auto G_left = vx_matmul(Udag,keep,kx,X,kx,D_in);         // (keep,D_in)

        auto Vtkdag = vx_dagger(Vtk,keep,ky);                    // (ky,keep)
        auto YV = vx_matmul(Y,D_in,ky,Vtkdag,ky,keep);           // (D_in,keep)
        std::vector<Cplx> G_right((size_t)D_in*keep);
        for (int i=0;i<D_in;++i)
        for (int j=0;j<keep;++j)
            G_right[i*keep+j] = YV[i*keep+j]/s[j];

        // new_arr[a,p,d] = sum_{b,c} G_left[a,b]*B[b,p,c]*G_right[c,d]
        std::vector<Cplx> AL_new((size_t)keep*d_g*keep,Cplx(0,0));
        for (int a=0;a<keep;++a)
        for (int p=0;p<d_g;++p)
        for (int d=0;d<keep;++d)
            {
            Cplx acc(0,0);
            for (int b=0;b<D_in;++b)
                {
                Cplx inner(0,0);
                for (int c=0;c<D_in;++c) inner += B[(b*d_g+p)*D_in+c]*G_right[c*keep+d];
                acc += G_left[a*D_in+b]*inner;
                }
            AL_new[(a*d_g+p)*keep+d] = acc;
            }
        // the isometry check of pyitensor's _canonicalize_periodic: a
        // truncation that discards too much weight leaves a tensor that is
        // not one, and the state read from it has no norm. The deviation
        // in directions of no Schmidt weight does not count.
        for (int a=0;a<keep;++a)
        for (int b=0;b<keep;++b)
            {
            Cplx g(0,0);
            for (int q=0;q<keep*d_g;++q) g += std::conj(AL_new[q*keep+a])*AL_new[q*keep+b];
            double dev = std::abs(g-Cplx(a==b ? 1.0 : 0.0,0.0));
            if (dev > 1e-4 && dev*(s[a]/s[0])*(s[b]/s[0]) > 1e-8)
                throw ITError("canonicalization produced a non-left-canonical tensor "
                              "(maxdim or cutoff discards too much weight)");
            }

        CanonResult out; out.AL = std::move(AL_new); out.D = keep; out.eta = eta_R;
        return out;
        }

    struct MixedGaugeResult { std::vector<Cplx> AR, C, AC; };

    // (AR,C,AC): completes a left-canonical grouped-supersite tensor AL
    // (D,d_g,D) to the full VUMPS mixed gauge -- C++ analogue of
    // pyitensor/vumps.py's own _complete_mixed_gauge (Vanderstraeten,
    // Haegeman, Verstraete, arXiv:1810.07006, Eq.(9)-(17), specialized to
    // an already-left-canonical input): factor AL's own dominant right
    // transfer-matrix fixed point r=C C^dagger (Hermitian PSD square
    // root), then AR:=C^-1 AL C, AC:=AL C. C's own pseudo-inverse is
    // obtained directly from the SAME eigendecomposition used to build C
    // (C is Hermitian PSD by construction: C = V diag(sqrt(evals)) V^H
    // implies pinv(C) = V diag(1/sqrt(evals) where >floor else 0) V^H),
    // rather than a separate general pinv routine.
    MixedGaugeResult
    vumps_complete_mixed_gauge(std::vector<Cplx> const& AL, int D, int d_g) const
        {
        auto E = vx_op_transfer_matrix(AL,D,d_g,AL,false,{});
        auto [r,eta] = vx_dominant_right_fixed_point(E,D);
        auto herm = vx_hermitize(r,D);
        std::vector<double> evals; std::vector<Cplx> evecs_col;
        vx_hermitian_eig_full(herm,D,evals,evecs_col);

        double top=0.0; for (double e : evals) top = std::max(top,e);
        double floor = top>0.0 ? 1e-12*top : 0.0;

        std::vector<Cplx> C((size_t)D*D,Cplx(0,0)), Cinv((size_t)D*D,Cplx(0,0));
        for (int i=0;i<D;++i)
        for (int j=0;j<D;++j)
            {
            Cplx accC(0,0), accCinv(0,0);
            for (int k=0;k<D;++k)
                {
                double ev = std::max(evals[k],0.0);
                double sroot = std::sqrt(ev);
                Cplx term = evecs_col[i+(size_t)k*D]*std::conj(evecs_col[j+(size_t)k*D]);
                accC += sroot*term;
                if (ev > floor) accCinv += (1.0/sroot)*term;
                }
            C[i*D+j] = accC;
            Cinv[i*D+j] = accCinv;
            }

        std::vector<Cplx> AR((size_t)D*d_g*D,Cplx(0,0));
        for (int a=0;a<D;++a)
        for (int p=0;p<d_g;++p)
        for (int d=0;d<D;++d)
            {
            Cplx acc(0,0);
            for (int b=0;b<D;++b)
                {
                Cplx inner(0,0);
                for (int c=0;c<D;++c) inner += AL[(b*d_g+p)*D+c]*C[c*D+d];
                acc += Cinv[a*D+b]*inner;
                }
            AR[(a*d_g+p)*D+d] = acc;
            }
        auto AC = vumps_compose_AL_C(AL,C,D,d_g);

        MixedGaugeResult out; out.AR=std::move(AR); out.C=std::move(C); out.AC=std::move(AC);
        return out;
        }

    // Contract a grouped-supersite MPO W (Dw,Dw,d_g,d_g, vumps_group_
    // automaton's own axis convention) against AL (D,d_g,D) sharing their
    // physical leg, Kronecker-merging (left_W,left_A) and (right_W,
    // right_A) into the grown tensor's own combined bond -- the n_uc=1
    // specialization of pyitensor idmrg.grow_by_mpo/_local_grow (VUMPS
    // always grows at the single-grouped-supersite level, see this
    // section's own top comment). Not yet canonicalized/truncated (see
    // vx_canonicalize_n1).
    static std::vector<Cplx>
    vx_grow_by_mpo_n1(std::vector<Cplx> const& W, int Dw, int d_g,
                       std::vector<Cplx> const& AL, int D)
        {
        int Dg = Dw*D;
        std::vector<Cplx> B((size_t)Dg*d_g*Dg,Cplx(0,0));
        for (int lw=0;lw<Dw;++lw)
        for (int la=0;la<D;++la)
        for (int so=0;so<d_g;++so)
        for (int rw=0;rw<Dw;++rw)
        for (int ra=0;ra<D;++ra)
            {
            Cplx acc(0,0);
            for (int si=0;si<d_g;++si)
                acc += W[((lw*Dw+rw)*d_g+si)*d_g+so]*AL[(la*d_g+si)*D+ra];
            int l = lw*D+la, rr = rw*D+ra;
            B[(size_t)(l*d_g+so)*Dg+rr] = acc;
            }
        return B;
        }

    // (e, source_l) -- C++ analogue of pyitensor/vumps.py's own
    // _energy_density_and_source_from_left, including the required
    // conj(r_AL) closing convention that function's own extensive
    // docstring derives and documents as load-bearing, not optional (see
    // that docstring for the full derivation and the D>1 bug it fixed).
    double
    vumps_energy_source_from_left(std::vector<Cplx> const& AL, int D, int d_g,
                                   std::vector<Cplx> const& h1,
                                   std::vector<PendingChan> const& pending,
                                   std::vector<Cplx> const& r_AL,
                                   std::vector<Cplx>& source_l) const
        {
        // Site pushes, O(D^3 d_g) per operator: a (D,D,D,D) tensor per
        // operator would be used once.
        std::vector<Cplx> I = vx_eye(D);
        source_l = vms_push_left(I,AL,D,d_g,h1,true);
        for (auto const& pc : pending)
            {
            auto inner = vms_push_left(I,AL,D,d_g,pc.mat_a,true);
            auto term = vms_push_left(inner,AL,D,d_g,pc.mat_b,true);
            for (int k=0;k<D*D;++k) source_l[k] += term[k];
            }
        return vx_trace_conjA_X(r_AL,source_l,D).real();
        }

    // Mirror of vumps_energy_source_from_left -- C++ analogue of
    // pyitensor/vumps.py's own _energy_density_and_source_from_right
    // (note the mat_a/mat_b order swap relative to the left version,
    // exactly matching that function's own term order).
    double
    vumps_energy_source_from_right(std::vector<Cplx> const& AR, int D, int d_g,
                                    std::vector<Cplx> const& h1,
                                    std::vector<PendingChan> const& pending,
                                    std::vector<Cplx> const& l_AR,
                                    std::vector<Cplx>& source_r) const
        {
        std::vector<Cplx> I = vx_eye(D);
        source_r = vms_push_right(I,AR,D,d_g,h1,true);
        for (auto const& pc : pending)
            {
            auto inner = vms_push_right(I,AR,D,d_g,pc.mat_b,true);
            auto term = vms_push_right(inner,AR,D,d_g,pc.mat_a,true);
            for (int k=0;k<D*D;++k) source_r[k] += term[k];
            }
        return vx_trace_conjA_X(l_AR,source_r,D).real();
        }

    // (I - T_A + P)[X] = rhs for the operator-free transfer T_A of one
    // tensor A, from the left or from the right, P[X] = I*trace(conj(fp)@X).
    // Above vms_dense_solve_max_ the map is applied by site pushes,
    // O(D^3 d_g) per BiCGSTAB step and no (D,D,D,D) tensor; at or below it
    // the matrix is formed anyway and vx_regularized_solve does it. With
    // rtol > 0, a loose solve, BiCGSTAB takes over above vx_dense_eig_max_;
    // x0 is its start (empty for none).
    std::vector<Cplx>
    vumps_regularized_site_solve(std::vector<Cplx> const& A, int D, int d_g,
                                  bool from_left, std::vector<Cplx> const& fp,
                                  std::vector<Cplx> const& rhs,
                                  std::vector<Cplx> const& x0 = {},
                                  double rtol = -1.0) const
        {
        std::vector<Cplx> I = vx_eye(D);
        if (D*D <= (rtol > 0.0 ? vx_dense_eig_max_ : vms_dense_solve_max_))
            return vx_regularized_solve(D,Cplx(1.0,0.0),
                                         vx_op_transfer_matrix(A,D,d_g,A,false,{}),
                                         from_left,I,fp,rhs);
        auto action = [&](std::vector<Cplx> const& x)->std::vector<Cplx>
            {
            auto Tx = from_left ? vms_push_left(x,A,D,d_g,{},false)
                                : vms_push_right(x,A,D,d_g,{},false);
            Cplx sc = vx_trace_conjA_X(fp,x,D);
            std::vector<Cplx> out((size_t)D*D);
            for (int k=0;k<D*D;++k) out[k] = x[k] - Tx[k] + I[k]*sc;
            return out;
            };
        bool ok = false;
        auto sol = vx_bicgstab_from(action,rhs,x0,D*D,rtol > 0.0 ? rtol : 1e-12,
                                    20*D*D,ok);
        if (ok) return sol;
        // The dense route rather than a non-converged iterate, as in
        // vx_regularized_solve.
        auto Mat = vx_build_linear_map(D,action);
        return vx_solve(Mat,D*D,rhs);
        }

    // GL -- C++ analogue of pyitensor/vumps.py's own _solve_left_environment.
    std::vector<Cplx>
    vumps_solve_left_environment(std::vector<Cplx> const& AL, int D, int d_g,
                                  std::vector<Cplx> const& r_AL,
                                  std::vector<Cplx> const& source_l, double e,
                                  std::vector<Cplx> const& x0 = {},
                                  double rtol = -1.0) const
        {
        std::vector<Cplx> I = vx_eye(D);
        std::vector<Cplx> rhs((size_t)D*D);
        for (int k=0;k<D*D;++k) rhs[k] = source_l[k] - e*I[k];
        return vumps_regularized_site_solve(AL,D,d_g,/*from_left=*/true,r_AL,rhs,x0,rtol);
        }

    // GR -- mirror of vumps_solve_left_environment, C++ analogue of
    // pyitensor/vumps.py's own _solve_right_environment.
    std::vector<Cplx>
    vumps_solve_right_environment(std::vector<Cplx> const& AR, int D, int d_g,
                                   std::vector<Cplx> const& l_AR,
                                   std::vector<Cplx> const& source_r, double e,
                                   std::vector<Cplx> const& x0 = {},
                                   double rtol = -1.0) const
        {
        std::vector<Cplx> I = vx_eye(D);
        std::vector<Cplx> rhs((size_t)D*D);
        for (int k=0;k<D*D;++k) rhs[k] = source_r[k] - e*I[k];
        return vumps_regularized_site_solve(AR,D,d_g,/*from_left=*/false,l_AR,rhs,x0,rtol);
        }

    // [(mat_a,mat_b,Lvec_a,Rvec_b)] -- one per pending channel, built once
    // per outer VUMPS iteration and reused across every H_AC/H_C matvec --
    // C++ analogue of pyitensor/vumps.py's own _precompute_bond_environments.
    std::vector<PendingBondEnv>
    vumps_precompute_bond_environments(std::vector<Cplx> const& AL, std::vector<Cplx> const& AR,
                                        int D, int d_g,
                                        std::vector<PendingChan> const& pending) const
        {
        std::vector<Cplx> I = vx_eye(D);
        std::vector<PendingBondEnv> out;
        out.reserve(pending.size());
        for (auto const& pc : pending)
            {
            PendingBondEnv be;
            be.mat_a = pc.mat_a; be.mat_b = pc.mat_b;
            be.Lvec_a = vms_push_left(I,AL,D,d_g,pc.mat_a,true);
            be.Rvec_b = vms_push_right(I,AR,D,d_g,pc.mat_b,true);
            out.push_back(std::move(be));
            }
        return out;
        }

    // H_AC[X] -- C++ analogue of pyitensor/vumps.py's own _h_ac_action.
    std::vector<Cplx>
    vumps_h_ac_action(std::vector<Cplx> const& X, int D, int d_g,
                       std::vector<Cplx> const& GL, std::vector<Cplx> const& GR,
                       std::vector<PendingBondEnv> const& bond_envs,
                       std::vector<Cplx> const& h1) const
        {
        auto Y = vx_apply_op_ket(h1,X,D,d_g);
        auto t1 = vx_cap_right(X,D,d_g,GR);
        for (size_t i=0;i<Y.size();++i) Y[i]+=t1[i];
        auto t2 = vx_cap_left(GL,X,D,d_g);
        for (size_t i=0;i<Y.size();++i) Y[i]+=t2[i];
        for (auto const& be : bond_envs)
            {
            auto t3 = vx_cap_right(vx_apply_op_ket(be.mat_a,X,D,d_g),D,d_g,be.Rvec_b);
            for (size_t i=0;i<Y.size();++i) Y[i]+=t3[i];
            auto t4 = vx_cap_left(be.Lvec_a,vx_apply_op_ket(be.mat_b,X,D,d_g),D,d_g);
            for (size_t i=0;i<Y.size();++i) Y[i]+=t4[i];
            }
        return Y;
        }

    // H_C[C] -- C++ analogue of pyitensor/vumps.py's own _h_c_action (C
    // treated as a (D,1,D) tensor, i.e. vx_cap_right/vx_cap_left called
    // with d_g=1 -- C's own flat (D,D) row-major layout already matches
    // that shape exactly, no reshaping needed).
    std::vector<Cplx>
    vumps_h_c_action(std::vector<Cplx> const& C, int D,
                      std::vector<Cplx> const& GL, std::vector<Cplx> const& GR,
                      std::vector<PendingBondEnv> const& bond_envs) const
        {
        auto Y = vx_cap_right(C,D,1,GR);
        auto t1 = vx_cap_left(GL,C,D,1);
        for (size_t i=0;i<Y.size();++i) Y[i]+=t1[i];
        for (auto const& be : bond_envs)
            {
            auto t2 = vx_cap_right(vx_cap_left(be.Lvec_a,C,D,1),D,1,be.Rvec_b);
            for (size_t i=0;i<Y.size();++i) Y[i]+=t2[i];
            }
        return Y;
        }

    // Above this, VUMPS's own H_AC/H_C ground-state solves go matrix-free
    // (vx_lanczos_ground_state); at or below it they are diagonalized
    // densely, exactly as this port always did. Same shape of split, and
    // the same reason for it, as ic_dense_eig_max_ above.
    //
    // The dense route costs O(n^3) for the zheev PLUS n calls to the
    // action to build the matrix at all, with n = D*d_g*D for H_AC. That
    // was written when this port's only validated models were TFIM/
    // Heisenberg at D<=3 with a ONE-site unit cell (d_g = 2 or 4, so
    // n <= 36 -- genuinely negligible, as vx_hermitian_ground_state's own
    // comment says). It is not negligible for a two-site unit cell of
    // native spinful sites: d_g = 4*4 = 16, so D=8 gives n = 1024 and
    // D=16 gives n = 4096, per outer iteration, per attempt, at every
    // step of the D-ramp. Measured on a (c,f) Kondo chain at D=8 in its
    // free limit, this backend had not returned an energy density after
    // 10 minutes at 100% CPU (the ramp had reached D=4), against 22.7 s
    // for the identical model through pyitensor's own VUMPS -- which
    // never forms these matrices, using _lanczos_ground_state on
    // _h_ac_action/_h_c_action instead. See
    // docs/known_issue_v3_vumps_no_return.md.
    //
    // Where to put the threshold follows from the two costs: dense is n
    // calls to the action (to build the matrix) plus O(n^3) for zheev,
    // while Lanczos is at most niter_lanczos calls plus an O(m^3) on a
    // tridiagonal of size m <= niter_lanczos. Dense therefore only wins
    // while n is of order niter_lanczos or below, which puts the natural
    // crossover in the tens, not the hundreds.
    //
    // 64 also keeps every case this port was originally validated on
    // (tests/test_vumps_v3.py, tests/test_vumps_correlator_v3.py) on the
    // exact dense path they were validated against -- those are TFIM/
    // Heisenberg with d_g = 2 or 4 at D <= 3, so n = D*d_g*D <= 36 -- and
    // so this is a pure extension to the regime that did not work at all
    // rather than a change to one that did.
    static constexpr int vx_dense_eig_max_ = 64;
    static constexpr int vx_lanczos_niter_ = 60;

    // The same split for H_eff(k), the excitation ansatz's own
    // eigenproblem (vumps_excitation_energies): at or below this
    // dimension (Dx*D) the matrix is assembled and diagonalized, above it
    // the lowest eigenvalues are found by Lanczos on vumps_h_eff_action
    // itself. Assembling costs Dx*D applications of H_eff(k), each of
    // which solves four channel resolvents, while Lanczos costs a few
    // tens of them per eigenvalue asked for, independent of the
    // dimension -- so the dense route only wins while the dimension is of
    // order the Lanczos iteration count.
    //
    // Measured on this port, over a 3-momentum scan with threads pinned,
    // dense against forced Lanczos on the SAME converged state (the
    // dense_max argument below is what forces it), n=1:
    //
    //   TFIM D=6   dim=36    0.033 s -> 0.022 s
    //   TFIM D=8   dim=64    0.161 s -> 0.067 s
    //   TFIM D=12  dim=144   1.523 s -> 0.419 s
    //   TFIM D=16  dim=256   9.048 s -> 1.696 s
    //   Heis D=10  dim=300   5.160 s -> 1.117 s
    //   Heis D=12  dim=432  14.671 s -> 2.459 s
    //
    // and n=2 (Heis D=8, dim=192) 1.422 s -> 1.243 s, n=3 (Heis D=10,
    // dim=300) 5.143 s -> 3.317 s: Lanczos is faster at every size
    // measured, by more the larger the problem, and the crossover is
    // therefore somewhere below dim=36 rather than at pyitensor
    // idmrg_excitations' own _DENSE_EIG_MAX=256 (measured there against
    // ARPACK, on a differently-priced application -- that number is not
    // transferable, so this one is measured here instead). 64 is chosen
    // above the crossover anyway, since the dense path is exact and
    // cannot fail while the absolute saving below it is milliseconds, and
    // it keeps every model this port was validated on -- TFIM/Heisenberg
    // at D<=4, so dim<=48 -- on the exact dense path it was validated
    // against.
    //
    // vumps_excitation_energies takes a `dense_max` argument that
    // overrides this, which is how a test reaches the Lanczos path on a
    // chain small enough for the dense answer to be the reference (a
    // static constexpr cannot be monkeypatched).
    static constexpr int vumps_h_eff_dense_max_ = 64;
    // Enough iterations for the lowest few pairs of a several-hundred
    // dimensional H_eff(k) without ever spending much more than the
    // dense build itself would (min(niter, dim) caps it in any case).
    static constexpr int vumps_h_eff_lanczos_niter_ = 300;
    // Residual demanded before an eigenvalue is accepted, and the larger
    // re-measured residual that still gets the whole answer refused --
    // pyitensor's own _ITERATIVE_EIG_TOL/_ITERATIVE_EIG_RESIDUAL_MAX.
    // The eigenvalue error is quadratic in the eigenvector residual for a
    // Hermitian operator, so 1e-10 here is cheap insurance for a
    // dispersion that is cross-checked against the other backend at that
    // same order.
    static constexpr double vumps_h_eff_residual_tol_ = 1e-10;
    static constexpr double vumps_h_eff_residual_max_ = 1e-7;

    // The Hamiltonian's own unit, for the VUMPS local solves' stopping tests
    // (vx_lanczos_ground_state's and vx_lanczos_lowest's `scale`/`unit`,
    // and the D-ramp's variational safety net): the largest |coefficient|
    // of its classified terms, skipping every term whose operator is a
    // multiple of the identity -- a constant, however it is spelled
    // (4c*Sz0*Sz0 is c*Id on a spin-1/2 site, and composes to a diagonal
    // (c/4)*Id matrix here). So it is proportional to s under H -> s*H,
    // blind to an energy offset. The tests use it as a CAP on their old
    // max(1,|lambda|) reference, and in place of their old absolute
    // constants only below 1, so at a unit of 1 or more nothing changes
    // for an ordinary Hamiltonian (see vx_lanczos_ground_state's `scale`).
    // Offset-free spectral quantities of H_AC itself were the alternative
    // and are the wrong size: its eigenvalue spread is ~4x the coupling on
    // the D=8 transverse-field Ising cell, which would loosen the test past
    // the requested tol at s=1. 1 when there is no non-constant term at
    // all (a zero or constant H), which leaves the old tests. The pyitensor
    // twin is vumps._hamiltonian_unit.
    static double
    vx_hamiltonian_unit(std::vector<IdmrgOnsite> const& onsite,
                         std::vector<IdmrgBond> const& bonds)
        {
        // whether a square row-major matrix is c*Id, relative to its own
        // largest element (a zero matrix counts, as 0*Id)
        auto is_identity_multiple = [](std::vector<Cplx> const& M)
            {
            int d = (int)std::lround(std::sqrt((double)M.size()));
            double mmax = 0.0;
            for (auto const& z : M) mmax = std::max(mmax,std::abs(z));
            double tol = 1e-12*mmax;
            for (int i=0;i<d;++i)
            for (int j=0;j<d;++j)
                {
                Cplx want = (i==j) ? M[0] : Cplx(0,0);
                if (std::abs(M[(size_t)i*d+j]-want) > tol) return false;
                }
            return true;
            };
        double unit = 0.0;
        for (auto const& o : onsite)
            if (!is_identity_multiple(o.mat)) unit = std::max(unit,std::abs(o.coef));
        for (auto const& b : bonds)
            {
            bool constant = is_identity_multiple(b.mat_a) && is_identity_multiple(b.mat_b);
            for (auto const& m : b.mats_mid) constant = constant && is_identity_multiple(m);
            if (!constant) unit = std::max(unit,std::abs(b.coef));
            }
        return (unit > 0.0) ? unit : 1.0;
        }

    // Lowest eigenpair of a Hermitian operator given ONLY by its action on
    // a flat length-n complex vector -- a direct C++ port of pyitensor/
    // dmrg.py's own _lanczos_ground_state (Lanczos with full
    // reorthogonalization, stopping early once the lowest Ritz value
    // stabilizes to `tol` relative), which is what pyitensor/vumps.py uses
    // for exactly these two solves. The small tridiagonal eigenproblem is
    // handed to the existing dense solver: it is niter x niter at most, so
    // its own O(m^3) is irrelevant next to one call to the action.
    //
    // `residual_tol`, when positive, replaces that eigenVALUE test with the
    // Ritz RESIDUAL test ||(H-lambda)v|| < residual_tol*max(1,|lambda|),
    // available for free from the tridiagonal problem as beta*|s_last|.
    // Which one a caller wants depends on whether it consumes the
    // eigenvalue or the eigenVECTOR: for a Hermitian operator the Ritz
    // value error is QUADRATIC in the eigenvector error, so stopping when
    // the value stops moving at 1e-12 leaves the vector accurate only to
    // ~1e-6. Right for finite DMRG, which reports energies; wrong for
    // VUMPS, whose convergence criterion is a norm difference between two
    // independently-solved eigenvectors (AC and C) -- which is why this
    // backend's own gauge mismatch floored at ~1e-6 and `converged` stayed
    // False at D>=8 while the energy was already right. Same fix, and the
    // same tol/10, as pyitensor/dmrg.py's own `residual_tol` (see its
    // docstring for the measurements); `tol` keeps its second job either
    // way (the `beta < tol` Krylov-breakdown test). Callers that pass
    // nothing are byte-identical to before this parameter existed.
    //
    // `scale`, when positive, is the operator's own unit, supplied by the
    // caller (the VUMPS drivers pass vx_hamiltonian_unit): the residual
    // test becomes ||(H-lambda)v|| <= residual_tol*min(scale,max(1,|lambda|))
    // and the breakdown beta <= tol*min(1,scale). max(1,|lambda|) alone is
    // neither free of the units nor of an energy offset, and the gauge
    // mismatch VUMPS tests for convergence floors at about
    // 2.7*residual_tol*max(1,|lambda_AC|)/gap: above the requested tol on
    // the D=8 transverse-field Ising cell at s*H for s <= 0.1 (2.7e-7 at
    // s=1e-4, 1.9e-3 at 1e-8) and at s=1 under an onsite constant of 10 to
    // 100 (2.2e-9), all converged=False (2026-09-25b audit, finding 24).
    // Capping it by the unit cures both, since an offset can only push
    // |lambda| up and the cap is offset-free, while leaving the old test
    // exactly as it was whenever max(1,|lambda|) <= unit, i.e. for every
    // ordinary Hamiltonian at unit scale or above. The unit alone, without
    // the old term under it, is too LOOSE above 1: on -4 SxSx - 2g Sz at
    // g=1 (unit 4, |lambda_AC| ~ 1.5) it made the critical D=8 run miss
    // tol (tests/test_lanczos_residual_criterion.py). The breakdown moves
    // with it: once the residual threshold is relative, an absolute 1e-12
    // would be the test that binds at small scale and stop an unconverged
    // solve.
    template <typename Fn>
    static std::pair<double,std::vector<Cplx>>
    vx_lanczos_ground_state(Fn&& action, std::vector<Cplx> v0, int n,
                             int niter, double tol=1e-12,
                             double residual_tol=-1.0, double scale=-1.0)
        {
        auto dot = [](std::vector<Cplx> const& a, std::vector<Cplx> const& b)
            {
            Cplx s(0,0);
            for (size_t i=0;i<a.size();++i) s += std::conj(a[i])*b[i];
            return s;
            };
        auto nrm = [&](std::vector<Cplx> const& a)
            { return std::sqrt(std::abs(dot(a,a))); };

        double beta0 = nrm(v0);
        if (beta0 <= 0.0)
            throw ITError("Chain::vx_lanczos_ground_state: zero start vector");
        for (auto& z : v0) z /= beta0;

        std::vector<std::vector<Cplx>> qs;
        qs.push_back(v0);
        std::vector<double> alphas, betas;

        auto w = action(qs[0]);
        double alpha = dot(qs[0],w).real();
        alphas.push_back(alpha);
        for (size_t i=0;i<w.size();++i) w[i] -= alpha*qs[0][i];

        // Lowest eigenvalue (and, on the iteration that returns, the
        // eigenvector) of the real symmetric tridiagonal built so far --
        // pyitensor's _tridiag_ground_value/_tridiag_ground_ritz.
        auto tridiag_ground = [&](bool want_vec, std::vector<Cplx>& vec)
            {
            int m = (int)alphas.size();
            std::vector<Cplx> T((size_t)m*m,Cplx(0,0));
            for (int i=0;i<m;++i) T[(size_t)i*m+i] = Cplx(alphas[i],0);
            for (int i=0;i+1<m;++i)
                {
                T[(size_t)i*m+(i+1)] = Cplx(betas[i],0);
                T[(size_t)(i+1)*m+i] = Cplx(betas[i],0);
                }
            auto [ev,evec] = vx_hermitian_ground_state(T,m);
            if (want_vec) vec = evec;
            return ev;
            };

        // Ritz vector from the tridiagonal eigenvector, in the original
        // space.
        auto expand = [&](std::vector<Cplx> const& yv)
            {
            std::vector<Cplx> out(n,Cplx(0,0));
            for (size_t k=0;k<qs.size();++k)
                for (int i=0;i<n;++i)
                    out[i] += yv[k]*qs[k][i];
            return out;
            };

        std::vector<Cplx> dummy;
        double prev_eval = tridiag_ground(false,dummy);
        int m = std::min(niter,n);
        for (int step=1; step<m; ++step)
            {
            double beta = nrm(w);
            if (residual_tol > 0.0)
                {
                // The k=1 Ritz vector is q itself and its residual is
                // exactly ||w|| = beta, so an already-converged warm start
                // returns after a SINGLE call to the action -- which is
                // where a late VUMPS iteration lives, and why this check
                // sits before the loop body rather than at the end of it.
                std::vector<Cplx> svec;
                double val = tridiag_ground(true,svec);
                double resid = beta*std::abs(svec.back());
                bool done = (scale > 0.0)
                    ? !(resid > residual_tol*std::min(scale,std::max(1.0,std::abs(val))))
                    : (resid < residual_tol*std::max(1.0,std::abs(val)));
                if (done) return {val,expand(svec)};
                }
            if ((scale > 0.0) ? !(beta > tol*std::min(1.0,scale)) : (beta < tol)) break;
            betas.push_back(beta);
            std::vector<Cplx> q_new(w.size());
            for (size_t i=0;i<w.size();++i) q_new[i] = w[i]/beta;
            qs.push_back(q_new);
            w = action(q_new);
            alpha = dot(q_new,w).real();
            alphas.push_back(alpha);
            auto const& q_prev = qs[qs.size()-2];
            for (size_t i=0;i<w.size();++i)
                w[i] -= alpha*q_new[i] + beta*q_prev[i];
            // Full reorthogonalization against every earlier Lanczos
            // vector, exactly as the Python original does -- the short
            // recurrence alone loses orthogonality fast enough to matter.
            for (size_t k=0;k+1<qs.size();++k)
                {
                Cplx c = dot(qs[k],w);
                for (size_t i=0;i<w.size();++i) w[i] -= c*qs[k][i];
                }
            if (residual_tol > 0.0) continue; // the residual test above owns stopping
            double cur_eval = tridiag_ground(false,dummy);
            if (std::abs(cur_eval-prev_eval) < tol*std::max(1.0,std::abs(cur_eval)))
                break;
            prev_eval = cur_eval;
            }

        std::vector<Cplx> yvec;
        double eval = tridiag_ground(true,yvec);
        return {eval,expand(yvec)};
        }

    // A deterministic pseudo-random unit-ish vector: a fixed linear
    // congruential sequence, so the same problem always makes the same
    // choice, run to run and machine to machine. Used as the start vector
    // of vx_lanczos_lowest's own Lanczos runs.
    //
    // A "nicer" start -- the constant vector pyitensor
    // idmrg_excitations._lowest_iterative hands ARPACK -- is the thing NOT
    // to use here, and the reason is worth keeping: a start vector with a
    // symmetry shares that symmetry with the whole Krylov space it
    // generates, so every eigenvector in another symmetry sector is
    // invisible to the run. Measured directly on the n_uc=2 Heisenberg
    // cell at D=2 (dim=12), whose H_eff(k) spectrum is pairwise degenerate
    // away from k=0: the constant start returned 0.298598886, 0.299768235,
    // 1.337377610 as the three lowest at k=0.37 where the dense answer is
    // 0.298598886, 0.298598886, 0.299768235 -- one copy of each degenerate
    // pair, everything after it shifted up by one, an error of 1.0 at
    // nev=3. A generic start plus the deflation below finds both copies.
    static std::vector<Cplx>
    vx_deterministic_start(int n, unsigned seed)
        {
        std::vector<Cplx> v((size_t)n);
        unsigned s = 2654435761u*(seed+1u) + 12345u;
        auto next = [&]()
            {
            s = s*1664525u + 1013904223u;
            return ((s>>8) & 0xFFFFFFu)/double(0x1000000u) - 0.5;
            };
        for (int i=0;i<n;++i)
            {
            double a = next(), b = next();
            v[i] = Cplx(a,b);
            }
        return v;
        }

    // The lowest `nev` EIGENVALUES of a Hermitian operator given only by
    // its action -- the sibling of vx_lanczos_ground_state above, which
    // keeps the lowest pair only. Written separately rather than by
    // generalizing that one, since every other caller of it must stay
    // byte-identical. Same Lanczos with full reorthogonalization; what
    // differs is the stopping test, the start vector, and what a request
    // for more than one eigenvalue does.
    //
    // Returns false, with nothing written to `evals_out`, whenever the
    // iteration did not produce `nev` eigenvalues it can vouch for -- the
    // caller is then expected to fall back to the dense path, exactly as
    // pyitensor idmrg_excitations._lowest_iterative returns None rather
    // than a bad answer. The iterative route is never allowed to be LESS
    // reliable than the dense one it replaces, only cheaper.
    //
    // `nev` eigenvalues are found by `nev` SEQUENTIAL runs, each on the
    // previous runs' converged eigenvectors deflated away, rather than by
    // reading the nev lowest Ritz values off one run. One run cannot do
    // it: a single-vector Krylov space contains at most one direction out
    // of any degenerate eigenspace, so the second copy of a degenerate
    // eigenvalue is simply absent from it, and the Ritz values below it
    // are then a list of DISTINCT eigenvalues rather than the lowest nev
    // of the spectrum. That is not a tolerance question and no residual
    // test catches it -- every Ritz pair returned is a genuine eigenpair
    // -- which is exactly why it is worth the extra runs (see
    // vx_deterministic_start for the measurement).
    //
    // Deflation is by SHIFT, y += shift*v<v,x>, not by projection: a
    // converged eigenvector is converged to `residual_tol`, not exactly,
    // so projecting it out leaves a little of it behind and the next run
    // can rediscover the same eigenvalue. Pushing it above the top of the
    // spectrum instead leaves the same leak harmless. The shift is taken
    // from the first run's own Ritz range, which bounds the spectrum from
    // below and is the only estimate of it available for free.
    //
    // `unit` is the operator's own unit (the VUMPS ground state's
    // vx_hamiltonian_unit, vumps_hunit_): wherever the tests below read
    // max(1,|lambda|) they read max(min(1,unit),|lambda|), and the 1e-12
    // breakdown is 1e-12*min(1,unit) -- covariant under H -> s*H below unit
    // scale, where max(1,.) was absolute (2026-09-25b audit, finding 24, by
    // reading), and the old tests exactly at a unit of 1 or more. |lambda|
    // can stay in them because H_eff(k)'s eigenvalues are excitation
    // energies, measured from the ground state, so an energy offset never
    // reaches them -- unlike the ground-state solves of
    // vx_lanczos_ground_state. unit=1, the default, is the old test.
    //
    // Three things here are not optional:
    //
    // - The stopping test is the RESIDUAL of the lowest Ritz pair
    //   (beta*|s_m|, free from the tridiagonal problem), never the
    //   "lowest Ritz value stopped moving" test vx_lanczos_ground_state
    //   uses by default. For a Hermitian operator the Ritz value error is
    //   quadratic in the eigenvector error, so a value that has stopped
    //   moving at 1e-12 leaves the vector accurate only to ~1e-6 -- and
    //   here the vector is not a diagnostic, it is what the NEXT run
    //   deflates against.
    // - Each accepted pair's residual is then RE-MEASURED against the
    //   undeflated operator, one extra application per pair, and anything
    //   above `residual_max` is refused. That is also what covers the
    //   Hermiticity question: Lanczos assumes a Hermitian operator, and
    //   the dense path Hermitizes its matrix, so were the H-vs-H^dagger
    //   asymmetry ever structural rather than the ~1e-11 noise it is
    //   measured to be, it would appear here as a residual this rejects.
    // - The values must come out ascending. A run that returns a value
    //   below the previous run's means an earlier run missed something,
    //   so the whole answer is refused rather than sorted into shape.
    //
    // A Krylov breakdown (beta below `tol`) before the lowest pair has
    // converged also returns false: the invariant subspace found is
    // genuine, but nothing here establishes that it contains the lowest
    // eigenvalue of the whole operator.
    template <typename Fn>
    static bool
    vx_lanczos_lowest(Fn&& action, int n, int nev, int niter,
                       double residual_tol, double residual_max,
                       std::vector<double>& evals_out, double unit=1.0,
                       std::vector<std::vector<Cplx>>* vecs_out=nullptr)
        {
        unit = std::min(1.0,unit); // see the `unit` comment above
        evals_out.clear();
        if (vecs_out) vecs_out->clear();
        if (nev < 1 || nev >= n) return false;
        auto dot = [](std::vector<Cplx> const& a, std::vector<Cplx> const& b)
            {
            Cplx s(0,0);
            for (size_t i=0;i<a.size();++i) s += std::conj(a[i])*b[i];
            return s;
            };
        auto nrm = [&](std::vector<Cplx> const& a)
            { return std::sqrt(std::abs(dot(a,a))); };

        std::vector<std::vector<Cplx>> found; // converged eigenvectors, orthonormal
        std::vector<double> vals;
        double shift = 0.0;
        int mmax = std::min(niter,n);

        for (int run=0; run<nev; ++run)
            {
            auto act = [&](std::vector<Cplx> const& x)
                {
                auto y = action(x);
                for (size_t f=0; f<found.size(); ++f)
                    {
                    Cplx c = dot(found[f],x);
                    for (int i=0;i<n;++i) y[i] += shift*c*found[f][i];
                    }
                return y;
                };

            // Start: a fresh deterministic vector per run, orthogonalized
            // against everything already found -- a run that started from
            // the previous one's own start could not see a second copy of
            // a degenerate eigenvalue, the deflation notwithstanding,
            // since that start has no component in the rest of the
            // eigenspace to begin with.
            auto v0 = vx_deterministic_start(n,(unsigned)run);
            for (auto const& f : found)
                {
                Cplx c = dot(f,v0);
                for (int i=0;i<n;++i) v0[i] -= c*f[i];
                }
            double beta0 = nrm(v0);
            if (!(beta0 > 0.0)) return false;
            for (auto& z : v0) z /= beta0;

            std::vector<std::vector<Cplx>> qs;
            qs.push_back(v0);
            std::vector<double> alphas, betas;

            auto w = act(qs[0]);
            double alpha = dot(qs[0],w).real();
            alphas.push_back(alpha);
            for (size_t i=0;i<w.size();++i) w[i] -= alpha*qs[0][i];

            // Lowest eigenpair (and the top Ritz value, which is what the
            // deflation shift is sized from) of the real symmetric
            // tridiagonal built so far.
            std::vector<double> ev;
            std::vector<Cplx> evec_col; // column-major, evec_col[i+j*m]
            auto tridiag_eig = [&]()
                {
                int m = (int)alphas.size();
                std::vector<Cplx> T((size_t)m*m,Cplx(0,0));
                for (int i=0;i<m;++i) T[(size_t)i*m+i] = Cplx(alphas[i],0);
                for (int i=0;i+1<m;++i)
                    {
                    T[(size_t)i*m+(i+1)] = Cplx(betas[i],0);
                    T[(size_t)(i+1)*m+i] = Cplx(betas[i],0);
                    }
                vx_hermitian_eig_full(T,m,ev,evec_col);
                return m;
                };

            bool converged = false;
            double val = 0.0;
            std::vector<Cplx> vec;
            for (int step=1; step<=mmax; ++step)
                {
                int m = tridiag_eig();
                double beta = nrm(w);
                if (beta*std::abs(evec_col[(m-1)]) < residual_tol*std::max(unit,std::abs(ev[0])))
                    {
                    val = ev[0];
                    vec.assign((size_t)n,Cplx(0,0));
                    for (int q=0;q<m;++q)
                        {
                        Cplx c = evec_col[q];
                        for (int i=0;i<n;++i) vec[i] += c*qs[q][i];
                        }
                    if (run == 0)
                        {
                        // Everything found later is pushed above the top
                        // of the spectrum, whose only free estimate is
                        // this run's own largest Ritz value (a lower
                        // bound on it -- hence the extra margin).
                        double spread = std::abs(ev.back()-ev[0]);
                        shift = 2.0*spread + 2.0*std::max(unit,std::abs(ev[0]));
                        }
                    converged = true;
                    break;
                    }
                if (step == mmax) break;
                if (beta < 1e-12*unit) return false; // invariant subspace, lowest not yet converged
                betas.push_back(beta);
                std::vector<Cplx> q_new(w.size());
                for (size_t i=0;i<w.size();++i) q_new[i] = w[i]/beta;
                qs.push_back(q_new);
                w = act(q_new);
                alpha = dot(q_new,w).real();
                alphas.push_back(alpha);
                auto const& q_prev = qs[qs.size()-2];
                for (size_t i=0;i<w.size();++i)
                    w[i] -= alpha*q_new[i] + beta*q_prev[i];
                // Full reorthogonalization against every earlier Lanczos
                // vector, as in vx_lanczos_ground_state (the short
                // recurrence alone loses orthogonality fast enough to
                // matter), and against the already-found eigenvectors,
                // which keeps the run inside the subspace the deflation
                // is meant to confine it to.
                for (size_t q=0;q+1<qs.size();++q)
                    {
                    Cplx c = dot(qs[q],w);
                    for (size_t i=0;i<w.size();++i) w[i] -= c*qs[q][i];
                    }
                for (auto const& f : found)
                    {
                    Cplx c = dot(f,w);
                    for (int i=0;i<n;++i) w[i] -= c*f[i];
                    }
                }
            if (!converged) return false;

            // Against the UNDEFLATED operator: this vector is orthogonal
            // to everything deflated, so the two actions agree on it, and
            // a residual that is small here is a statement about the
            // operator the caller actually asked about.
            auto Hv = action(vec);
            double r2 = 0.0;
            for (int i=0;i<n;++i)
                {
                Cplx d = Hv[i] - val*vec[i];
                r2 += std::norm(d);
                }
            if (std::sqrt(r2) > residual_max*std::max(unit,std::abs(val))) return false;
            if (!vals.empty() && val < vals.back() - residual_max*std::max(unit,std::abs(val)))
                return false; // an earlier run missed one -- refuse the whole answer

            // Re-orthonormalize before storing: the deflation and the
            // residual test both assume `found` is an orthonormal set.
            for (auto const& f : found)
                {
                Cplx c = dot(f,vec);
                for (int i=0;i<n;++i) vec[i] -= c*f[i];
                }
            double nv = nrm(vec);
            if (!(nv > 0.0)) return false;
            for (auto& z : vec) z /= nv;
            found.push_back(vec);
            vals.push_back(val);
            }

        evals_out = vals;
        // The converged, orthonormal eigenvectors, in the same order, for
        // the caller that needs more than the values (the spectral weights
        // of vumps_spectral_weights); nullptr, the default, changes nothing.
        if (vecs_out) *vecs_out = found;
        return true;
        }

    // An eigenvector is defined only up to a phase, and VUMPS solves H_AC
    // and H_C INDEPENDENTLY -- so nothing ties their phases together, while
    // vumps_gauge_mismatch compares them directly. Each solve is
    // warm-started from the previous iteration's own vector, so aligning
    // every new vector with the one it started from keeps the pair
    // consistent by induction (AC = AL@C exactly at iteration 0).
    //
    // pyitensor/vumps.py, whose Ritz vectors come from a real symmetric
    // tridiagonal, only has to flip a SIGN, and records what it costs to
    // skip: on a D=8 TFIM chain 11 of every 100 iterations reported a gauge
    // mismatch of 4.0 for a state whose true mismatch was ~1e-6, making
    // both the convergence test and the reported diagnostic a coin flip.
    // Here the vector can also come from zheev on the dense H_AC/H_C
    // (vx_dense_eig_max_ and below), which fixes no phase at all, so this
    // removes the whole phase rather than just the sign -- reducing exactly
    // to the reference's sign flip whenever the overlap is real.
    static void
    vx_align_phase(std::vector<Cplx> const& ref, std::vector<Cplx>& v)
        {
        if (ref.size() != v.size()) return;
        Cplx z(0,0);
        for (size_t i=0;i<v.size();++i) z += std::conj(ref[i])*v[i];
        double a = std::abs(z);
        if (a < 1e-300) return;
        Cplx ph = std::conj(z)/a;
        for (auto& x : v) x *= ph;
        }

    // Dense (D*d_g*D)x(D*d_g*D) matrix representing H_AC, built one basis
    // vector at a time.
    std::vector<Cplx>
    vumps_build_h_ac_dense(int D, int d_g, std::vector<Cplx> const& GL, std::vector<Cplx> const& GR,
                            std::vector<PendingBondEnv> const& bond_envs,
                            std::vector<Cplx> const& h1) const
        {
        int n = D*d_g*D;
        std::vector<Cplx> H((size_t)n*n,Cplx(0,0));
        std::vector<Cplx> e(n,Cplx(0,0));
        for (int j=0;j<n;++j)
            {
            e[j]=Cplx(1,0);
            auto col = vumps_h_ac_action(e,D,d_g,GL,GR,bond_envs,h1);
            for (int i=0;i<n;++i) H[i*n+j]=col[i];
            e[j]=Cplx(0,0);
            }
        return H;
        }

    // Dense (D*D)x(D*D) matrix representing H_C.
    std::vector<Cplx>
    vumps_build_h_c_dense(int D, std::vector<Cplx> const& GL, std::vector<Cplx> const& GR,
                           std::vector<PendingBondEnv> const& bond_envs) const
        {
        int n = D*D;
        std::vector<Cplx> H((size_t)n*n,Cplx(0,0));
        std::vector<Cplx> e(n,Cplx(0,0));
        for (int j=0;j<n;++j)
            {
            e[j]=Cplx(1,0);
            auto col = vumps_h_c_action(e,D,GL,GR,bond_envs);
            for (int i=0;i<n;++i) H[i*n+j]=col[i];
            e[j]=Cplx(0,0);
            }
        return H;
        }

    // New (AL,AR) from the just-solved (AC,C) via the orthogonal-
    // Procrustes least-squares update -- C++ analogue of pyitensor/
    // vumps.py's own _update_AL_AR. Uses the identity that, in ECONOMY
    // SVD form (A=U*diag(s)*Vt, k=min(m,n)), the nearest isometry to A
    // (in either the "left" or "right" scipy.linalg.polar sense) is
    // always U@Vt -- derived directly (see this file's own development
    // notes): scipy's polar(A,side) factors A=W*P ('right', W: m x n
    // isometry columns when m>=n) or A=P*W ('left', W: m x n isometry
    // rows when m<=n); in both cases W=U_econ@Vt_econ, only P differs
    // (V*diag(s)*Vt vs U*diag(s)*Ut) -- and _update_AL_AR only ever needs
    // W, never P, so both calls reduce to the same "economy SVD then
    // U@Vt" recipe regardless of which `side` pyitensor's own call used.
    static std::pair<std::vector<Cplx>,std::vector<Cplx>>
    vumps_update_AL_AR(std::vector<Cplx> const& AC, int D, int d_g, std::vector<Cplx> const& C)
        {
        // AC's own (l*d_g+p)*D+r row-major flat layout already IS AC
        // reshaped (D*d_g,D) row-major (row=(l,p), col=r) -- no data
        // movement needed for this first reshape.
        auto [U1,Vt1] = vx_economy_svd(AC,D*d_g,D);
        auto U_l = vx_matmul(U1,D*d_g,D,Vt1,D,D); // (D*d_g,D)
        auto [Uc,Vtc] = vx_economy_svd(C,D,D);
        auto U_c = vx_matmul(Uc,D,D,Vtc,D,D); // (D,D)
        auto U_c_dag = vx_dagger(U_c,D,D);
        auto AL_new = vx_matmul(U_l,D*d_g,D,U_c_dag,D,D); // (D*d_g,D) == (D,d_g,D) flat

        // AC's own flat layout, reinterpreted with row=l, col=(p*D+r), IS
        // exactly AC reshaped (D,d_g*D) row-major -- again no data movement.
        auto [U2,Vt2] = vx_economy_svd(AC,D,d_g*D);
        auto U_r = vx_matmul(U2,D,D,Vt2,D,d_g*D); // (D,d_g*D)
        auto AR_new = vx_matmul(U_c_dag,D,D,U_r,D,d_g*D); // (D,d_g*D) == (D,d_g,D) flat
        return {AL_new,AR_new};
        }

    // The (AL,AR) of the next iteration of a run that stalls, by Anderson
    // extrapolation of its last steps, else `AL`, `AR` as they are -- C++ twin
    // of pyitensor/vumps.py's _StallAccelerator.__call__. `AL0`, `AR0` entered
    // the iteration, `AL`, `AR` came out of it; C[n] is the bond on the right
    // of site n. The least squares goes through its normal equations, whose
    // cutoff is the square of the 1e-3 there.
    static void
    vumps_accelerate(VumpsStall& st, double mismatch, int D,
                     std::vector<std::vector<Cplx>> const& AL0,
                     std::vector<std::vector<Cplx>> const& AR0,
                     std::vector<std::vector<Cplx>>& AL,
                     std::vector<std::vector<Cplx>>& AR,
                     std::vector<std::vector<Cplx>> const& C)
        {
        auto& mm = st.mismatches;
        mm.push_back(mismatch);
        size_t n_uc = AL.size();
        if (mismatch > VumpsStall::max_mismatch || mm.size() <= VumpsStall::lag
            || (st.steps.empty() && mismatch < 0.5*mm[mm.size()-1-VumpsStall::lag]))
            { st.steps.clear(); return; }
        if (!st.steps.empty() && mismatch > 100*st.steps.front().mismatch)
            { st.steps.clear(); mm.clear(); return; } // it went away: start over
        VumpsStall::Step now;
        now.mismatch = mismatch;
        for (int side=0;side<2;++side)
        for (size_t n=0;n<n_uc;++n)
            {
            auto const& f = side==0 ? AL[n] : AR[n];
            auto const& x = side==0 ? AL0[n] : AR0[n];
            std::vector<Cplx> diff(f.size());
            for (size_t i=0;i<f.size();++i) diff[i] = f[i]-x[i];
            int other = (int)f.size()/D; // D*d
            auto w = side==0 ? vx_matmul(diff,other,D,C[n],D,D)
                             : vx_matmul(C[(n+n_uc-1)%n_uc],D,D,diff,D,other);
            now.res.insert(now.res.end(),w.begin(),w.end());
            now.flat.insert(now.flat.end(),f.begin(),f.end());
            }
        if (st.steps.size() > VumpsStall::depth) st.steps.erase(st.steps.begin());
        st.steps.push_back(now);
        int m = (int)st.steps.size()-1;
        if (m < 2) return;
        auto const& s = st.steps;
        size_t N = now.res.size();
        std::vector<Cplx> gram((size_t)m*m,Cplx(0,0)), rhs(m,Cplx(0,0));
        for (int a=0;a<m;++a)
            {
            for (int b=0;b<m;++b)
                for (size_t i=0;i<N;++i)
                    gram[a*m+b] += std::conj(s[a+1].res[i]-s[a].res[i])
                                   *(s[b+1].res[i]-s[b].res[i]);
            for (size_t i=0;i<N;++i)
                rhs[a] += std::conj(s[a+1].res[i]-s[a].res[i])*now.res[i];
            }
        std::vector<double> ev; std::vector<Cplx> evec;
        vx_hermitian_eig_full(gram,m,ev,evec);
        std::vector<Cplx> gamma(m,Cplx(0,0));
        for (int k=0;k<m;++k)
            {
            if (!(ev[k] > 1e-6*ev[m-1])) continue;
            Cplx c(0,0);
            for (int a=0;a<m;++a) c += std::conj(evec[a+(size_t)k*m])*rhs[a];
            for (int a=0;a<m;++a) gamma[a] += evec[a+(size_t)k*m]*c/ev[k];
            }
        auto flat = now.flat;
        for (int a=0;a<m;++a)
            for (size_t i=0;i<flat.size();++i)
                flat[i] -= gamma[a]*(s[a+1].flat[i]-s[a].flat[i]);
        size_t pos = 0;
        for (int side=0;side<2;++side)
        for (size_t n=0;n<n_uc;++n)
            {
            auto& f = side==0 ? AL[n] : AR[n];
            int other = (int)f.size()/D;
            int rows = side==0 ? other : D, cols = side==0 ? D : other;
            std::vector<Cplx> T(flat.begin()+pos,flat.begin()+pos+f.size());
            pos += f.size();
            auto [U,Vt] = vx_economy_svd(T,rows,cols);
            f = vx_matmul(U,rows,D,Vt,D,cols);
            }
        }

    // ||AC-AL@C||+||AC-C@AR||, normalized by ||AC|| -- C++ analogue of
    // pyitensor/vumps.py's own _gauge_mismatch (called with the SAME
    // (AL,AR) that were held fixed while solving for this AC/C -- see
    // that function's own docstring for why, not the freshly-refit
    // vumps_update_AL_AR(AC,C) output). In a cell of several sites C is the
    // bond on the right of the site and C_left the one on its left.
    static double
    vumps_gauge_mismatch(std::vector<Cplx> const& AC, std::vector<Cplx> const& C,
                          std::vector<Cplx> const& AL, std::vector<Cplx> const& AR,
                          int D, int d_g, std::vector<Cplx> const* C_left=nullptr)
        {
        auto const& Cl = C_left ? *C_left : C;
        auto lhs1 = vumps_compose_AL_C(AL,C,D,d_g);
        std::vector<Cplx> lhs2((size_t)D*d_g*D,Cplx(0,0));
        for (int l=0;l<D;++l)
        for (int p=0;p<d_g;++p)
        for (int r=0;r<D;++r)
            {
            Cplx acc(0,0);
            for (int m=0;m<D;++m) acc += Cl[l*D+m]*AR[(m*d_g+p)*D+r];
            lhs2[(l*d_g+p)*D+r] = acc;
            }
        double norm_ac=0.0;
        for (auto const& v : AC) norm_ac += std::norm(v);
        norm_ac = std::sqrt(norm_ac);
        if (norm_ac==0.0) return 0.0;
        double d1=0.0, d2=0.0;
        for (size_t i=0;i<AC.size();++i)
            {
            d1 += std::norm(AC[i]-lhs1[i]);
            d2 += std::norm(AC[i]-lhs2[i]);
            }
        return (std::sqrt(d1)+std::sqrt(d2))/norm_ac;
        }

    // GL/GR/e_cell/bond_envs from the current (AL,AR) -- one full
    // per-iteration environment build -- C++ analogue of pyitensor/
    // vumps.py's own _environments.
    // `C` is the state's own bond matrix, and the fixed points it names
    // are PREFERRED over the eigensolver's whenever they actually
    // reproduce themselves -- see vx_choose_fixed_point for why that
    // ordering rather than the failure-fallback one this used to have, and
    // vms_environments for the sequential path's identical treatment.
    // Empty keeps the pure eigensolver route (and every result
    // byte-identical to it).
    //
    // `warm`: as for vms_environments.
    VumpsEnv
    vumps_build_environments(std::vector<Cplx> const& AL, std::vector<Cplx> const& AR,
                              int D, int d_g, std::vector<Cplx> const& h1,
                              std::vector<PendingChan> const& pending,
                              std::vector<Cplx> const& C = {},
                              VumpsWarm* warm = nullptr) const
        {
        const bool loose = warm && warm->rtol > 0.0 && !C.empty();
        // The transfer maps as (D,D,D,D) tensors only at or below
        // vms_dense_solve_max_ (D<=16); above it one application is a site
        // push, O(D^3 d_g), and no D^4 array exists.
        const bool dense = D*D <= vms_dense_solve_max_;
        std::vector<Cplx> E_AL, E_AR;
        if (dense && !loose)
            {
            E_AL = vx_op_transfer_matrix(AL,D,d_g,AL,false,{});
            E_AR = vx_op_transfer_matrix(AR,D,d_g,AR,false,{});
            }
        VxAction act_r = [&](std::vector<Cplx> const& X)
            {
            return dense ? vx_apply_transfer(E_AL,D,X)
                         : vms_push_right(X,AL,D,d_g,{},false);
            };
        VxAction act_l = [&](std::vector<Cplx> const& X)
            {
            return dense ? vx_apply_transfer_from_left(E_AR,D,X)
                         : vms_push_left(X,AR,D,d_g,{},false);
            };
        std::vector<Cplx> bond_r, bond_l;
        if (!C.empty()) std::tie(bond_r,bond_l) = vx_bond_fixed_points(C,D);
        auto r_AL = loose ? bond_r : vx_choose_fixed_point(
            act_r,
            [&]{ return vx_hermitize(dense ? vx_dominant_right_fixed_point(E_AL,D).first
                                           : vx_action_fixed_point(act_r,D),D); },
            bond_r,D);
        auto l_AR = loose ? bond_l : vx_choose_fixed_point(
            act_l,
            [&]{ return vx_hermitize(dense ? vx_dominant_left_fixed_point(E_AR,D).first
                                           : vx_action_fixed_point(act_l,D),D); },
            bond_l,D);

        std::vector<Cplx> source_l, source_r;
        double e_L = vumps_energy_source_from_left(AL,D,d_g,h1,pending,r_AL,source_l);
        double e_R = vumps_energy_source_from_right(AR,D,d_g,h1,pending,l_AR,source_r);

        VumpsEnv env;
        const std::vector<Cplx> none;
        double rtol = loose ? warm->rtol : -1.0;
        env.GL = vumps_solve_left_environment(AL,D,d_g,r_AL,source_l,e_L,
                                              warm ? warm->GL : none,rtol);
        env.GR = vumps_solve_right_environment(AR,D,d_g,l_AR,source_r,e_R,
                                               warm ? warm->GR : none,rtol);
        if (warm) { warm->GL = env.GL; warm->GR = env.GR; }
        env.bond_envs = vumps_precompute_bond_environments(AL,AR,D,d_g,pending);
        env.e_cell = 0.5*(e_L+e_R);
        return env;
        }

    // One full VUMPS attempt (random or warm-started start) run to
    // convergence or maxiter -- C++ analogue of pyitensor/vumps.py's own
    // _vumps_single_run.
    VumpsRunResult
    vumps_single_run(int D, int d_g, std::vector<Cplx> const& h1,
                      std::vector<PendingChan> const& pending,
                      double tol, int maxiter, int niter_lanczos,
                      VumpsInit const* init, std::mt19937_64& rng,
                      double hunit=1.0) const
        {
        VumpsInit start = init ? *init : vumps_random_init(D,d_g,rng);
        auto AL = start.AL, AR = start.AR, C = start.C;
        auto AC = vumps_compose_AL_C(AL,C,D,d_g);

        bool converged=false; double mismatch=0.0; int it=0;
        VumpsEnv env;
        // the inner solves follow the mismatch, GL and GR start from the last
        VumpsInnerTolerance inner(tol,maxiter);
        VumpsStall stall;
        VumpsWarm warm;
        for (it=0; it<maxiter; ++it)
            {
            warm.rtol = inner.rtol;
            env = vumps_build_environments(AL,AR,D,d_g,h1,pending,C,&warm);

            // Dense diagonalization below vx_dense_eig_max_, matrix-free
            // Lanczos above it -- see that constant's own comment for why
            // the split exists and why the threshold sits where it does.
            // The Lanczos start vector is the CURRENT AC (resp. C), which
            // is what pyitensor/vumps.py passes too: successive outer
            // iterations move the solution only a little, so a warm start
            // converges in a handful of Krylov vectors.
            int n_ac = D*d_g*D;
            std::vector<Cplx> AC_new;
            if (n_ac <= vx_dense_eig_max_)
                {
                auto HAC = vumps_build_h_ac_dense(D,d_g,env.GL,env.GR,env.bond_envs,h1);
                AC_new = vx_hermitian_ground_state(HAC,n_ac).second;
                }
            else
                {
                auto act = [&](std::vector<Cplx> const& X)
                    { return vumps_h_ac_action(X,D,d_g,env.GL,env.GR,env.bond_envs,h1); };
                // See vx_lanczos_ground_state's own comment on residual_tol:
                // the mismatch below compares eigenVECTORS; and on `scale`,
                // the Hamiltonian's unit the residual is measured in.
                AC_new = vx_lanczos_ground_state(act,AC,n_ac,niter_lanczos,
                                                  1e-12,inner.lanczos,hunit).second;
                }
            vx_align_phase(AC,AC_new);
            int n_c = D*D;
            std::vector<Cplx> C_new;
            if (n_c <= vx_dense_eig_max_)
                {
                auto HC = vumps_build_h_c_dense(D,env.GL,env.GR,env.bond_envs);
                C_new = vx_hermitian_ground_state(HC,n_c).second;
                }
            else
                {
                auto act = [&](std::vector<Cplx> const& X)
                    { return vumps_h_c_action(X,D,env.GL,env.GR,env.bond_envs); };
                C_new = vx_lanczos_ground_state(act,C,n_c,niter_lanczos,
                                                 1e-12,inner.lanczos,hunit).second;
                }
            vx_align_phase(C,C_new);

            mismatch = vumps_gauge_mismatch(AC_new,C_new,AL,AR,D,d_g);

            AC = AC_new; C = C_new;
            auto [AL_new,AR_new] = vumps_update_AL_AR(AC,D,d_g,C);
            std::swap(AL,AL_new); std::swap(AR,AR_new); // *_new is the old one
            if (inner.update(mismatch)) { converged=true; break; }
            if (it<maxiter-1)
                {
                std::vector<std::vector<Cplx>> al{AL}, ar{AR};
                vumps_accelerate(stall,mismatch,D,{AL_new},{AR_new},al,ar,{C});
                AL = al[0]; AR = ar[0];
                }
            }

        // GL/GR/e_cell above are one step stale (built from this
        // iteration's own INPUT AL/AR) -- refresh once more against the
        // FINAL AL/AR before returning, exactly like pyitensor's own
        // _vumps_single_run does at its own return point.
        warm.rtol = -1.0;
        env = vumps_build_environments(AL,AR,D,d_g,h1,pending,C,&warm);

        VumpsRunResult out;
        out.AL=AL; out.AR=AR; out.C=C; out.GL=env.GL; out.GR=env.GR;
        out.e_cell=env.e_cell; out.converged=converged;
        out.niter=std::min(it+1,maxiter); out.mismatch=mismatch;
        return out;
        }

    // Everything the excitation ansatz needs that does not depend on
    // momentum k -- built once per converged vumps_ground_state() and
    // cached (have_vumps_exc_env_) until the next one -- C++ analogue of
    // pyitensor/idmrg_excitations.py's own build_excitation_environment/
    // ExcitationEnvironment.
    void
    vumps_build_excitation_environment()
        {
        int D=vumps_D_, d_g=vumps_dg_, Dw=vumps_Dw_;
        auto const& AL=vumps_AL_; auto const& AR=vumps_AR_; auto const& C=vumps_C_;
        auto const& GL=vumps_GL_; auto const& GR=vumps_GR_; auto const& W=vumps_W_;
        auto h1 = vumps_onsite_matrix(W,Dw,d_g);
        auto pending = vumps_pending_channels(W,Dw,d_g);
        auto bond_envs = vumps_precompute_bond_environments(AL,AR,D,d_g,pending);
        std::vector<Cplx> I = vx_eye(D);

        vumps_GLfull_S_ = I; vumps_GLfull_F_ = GL;
        vumps_GRfull_F_ = I; vumps_GRfull_S_ = GR;
        vumps_GLfull_pending_.clear(); vumps_GRfull_pending_.clear();
        for (auto const& be : bond_envs)
            {
            vumps_GLfull_pending_.push_back(be.Lvec_a);
            vumps_GRfull_pending_.push_back(be.Rvec_b);
            }

        vumps_E_RL_ = vx_op_transfer_matrix(AR,D,d_g,AL,false,{}); // ket=AR,bra=AL
        vumps_E_LR_ = vx_op_transfer_matrix(AL,D,d_g,AR,false,{}); // ket=AL,bra=AR
        std::tie(vumps_r_RL_,vumps_l_RL_) = vx_mixed_fixed_points(vumps_E_RL_,D);
        std::tie(vumps_r_LR_,vumps_l_LR_) = vx_mixed_fixed_points(vumps_E_LR_,D);

        vumps_VL_ = vumps_null_space_left(AL,D,d_g);

        auto AC = vumps_compose_AL_C(AL,C,D,d_g);
        auto HAC_action = vumps_h_ac_action(AC,D,d_g,GL,GR,bond_envs,h1);
        Cplx num(0,0), den(0,0);
        for (size_t i=0;i<AC.size();++i)
            {
            num += std::conj(AC[i])*HAC_action[i];
            den += std::conj(AC[i])*AC[i];
            }
        vumps_lam_AC_ = (num/den).real();

        // Every field the resolvents are built from has just been
        // replaced, so whatever momentum they were holding is stale --
        // and this is the one place a rebuild can happen, so it is the
        // one place that has to say so.
        have_vumps_exc_resolvents_ = false;

        have_vumps_exc_env_ = true;
        }

    // V_L: (D*d_g, Dx) isometry spanning the null space of AL's own
    // (reshaped D*d_g x D) adjoint -- C++ analogue of pyitensor
    // idmrg_excitations._null_space_left, obtained here from the FULL
    // SVD's own U factor (columns D..D*d_g-1) rather than scipy's
    // dedicated null_space() -- mathematically identical (both are the
    // orthogonal complement of AL_mat's own column space, computed via
    // the same underlying SVD).
    static std::vector<Cplx>
    vumps_null_space_left(std::vector<Cplx> const& AL, int D, int d_g)
        {
        auto Ufull = vx_full_svd_U(AL,D*d_g,D); // (D*d_g,D*d_g) row-major
        int Dgd = D*d_g;
        int Dx = Dgd - D;
        std::vector<Cplx> V_L((size_t)Dgd*std::max(Dx,0));
        for (int i=0;i<Dgd;++i)
        for (int j=0;j<Dx;++j)
            V_L[i*Dx+j] = Ufull[i*Dgd + (D+j)];
        return V_L;
        }

    // The generic "left-channel-environment * ket * H[site] *
    // right-channel-environment" contraction H_eff(k) is built from three
    // times -- C++ analogue of pyitensor idmrg_excitations.
    // _full_channel_contraction.
    std::vector<Cplx>
    vumps_full_channel_contraction(std::vector<Cplx> const& left_S, std::vector<Cplx> const& left_F,
                                    std::vector<std::vector<Cplx>> const& left_pending,
                                    std::vector<Cplx> const& ket, int D, int d_g,
                                    std::vector<Cplx> const& right_S, std::vector<Cplx> const& right_F,
                                    std::vector<std::vector<Cplx>> const& right_pending,
                                    std::vector<Cplx> const& h1,
                                    std::vector<PendingChan> const& pending) const
        {
        auto Y = vx_cap_left(left_S, vx_cap_right(vx_apply_op_ket(h1,ket,D,d_g),D,d_g,right_F), D,d_g);
        auto t2 = vx_cap_left(left_F, vx_cap_right(ket,D,d_g,right_F), D,d_g);
        for (size_t i=0;i<Y.size();++i) Y[i]+=t2[i];
        auto t3 = vx_cap_left(left_S, vx_cap_right(ket,D,d_g,right_S), D,d_g);
        for (size_t i=0;i<Y.size();++i) Y[i]+=t3[i];
        for (size_t idx=0; idx<pending.size(); ++idx)
            {
            auto tA = vx_cap_left(left_S,
                vx_cap_right(vx_apply_op_ket(pending[idx].mat_a,ket,D,d_g),D,d_g,right_pending[idx]), D,d_g);
            for (size_t i=0;i<Y.size();++i) Y[i]+=tA[i];
            auto tB = vx_cap_left(left_pending[idx],
                vx_cap_right(vx_apply_op_ket(pending[idx].mat_b,ket,D,d_g),D,d_g,right_F), D,d_g);
            for (size_t i=0;i<Y.size();++i) Y[i]+=tB[i];
            }
        return Y;
        }

    // This momentum's two channel resolvents, built on first use and kept
    // until the momentum changes (or until the excitation environment is
    // rebuilt, which clears them) -- C++ analogue of pyitensor
    // idmrg_excitations._resolvents_for.
    //
    // Both depend only on k and on the momentum-independent environment,
    // never on the excitation tensor B, which is what makes the cache
    // correct: one vumps_excitation_energies call applies H_eff(k)
    // hundreds of times, each with a different B, and every one of those
    // applications used to rebuild BOTH maps from scratch -- D*D
    // applications of the action to materialize each, plus an O(D^6)
    // factorization, which was the dominant cost of the whole ansatz at
    // any non-trivial bond dimension. Measured over a 3-momentum scan
    // with threads pinned to one core, this cache alone (before
    // vumps_h_eff_dense_max_'s own Lanczos path existed) took a D=16 TFIM
    // chain from 164.1 s to 10.3 s and an n_uc=2 Heisenberg chain at
    // D=10 from 15.6 s to 5.4 s, the latter reproducing its dispersion to
    // every one of the 12 digits printed.
    //
    // ONE momentum is held, not a map over every k a scan visits: the win
    // is entirely within a single eigensolve, while excitation_gap()
    // scans 41 momenta and a map would hold 41 pairs of factors at once
    // (at D=32 that is 41*2*128 MB). The key is the exact double, since
    // the caller threads the same k through a whole eigensolve, so
    // equality always hits and a near-miss would only cost a rebuild.
    void
    vumps_exc_resolvents(double k) const
        {
        if (have_vumps_exc_resolvents_ && vumps_exc_resolvent_k_ == k) return;
        int D = vumps_D_;
        Cplx phase = std::exp(Cplx(0.0,1.0)*k);
        vumps_exc_resolvent_L_ = vx_resolvent_build(D,1.0/phase,vumps_E_RL_,
                                                     /*from_left=*/true,
                                                     vumps_l_RL_,vumps_r_RL_);
        vumps_exc_resolvent_R_ = vx_resolvent_build(D,phase,vumps_E_LR_,
                                                     /*from_left=*/false,
                                                     vumps_l_LR_,vumps_r_LR_);
        vumps_exc_resolvent_k_ = k;
        have_vumps_exc_resolvents_ = true;
        }

    // GBL(k) -- the channel-resolved "the excitation has already happened
    // somewhere to the left" environment (MPSKit's own lBs) -- C++
    // analogue of pyitensor idmrg_excitations._build_GBL. See that
    // function's own extensive docstring for the recursion derivation and
    // the two subtle points it documents (the momentum-phase direction,
    // and why channel F's own source needs a B inserted directly into its
    // identity self-loop, closed against GL_full[F] -- confirmed there to
    // be load-bearing for D>1 Hermiticity, not optional).
    VumpsChannelMap
    vumps_build_GBL(double k, std::vector<Cplx> const& B) const
        {
        int D=vumps_D_, d_g=vumps_dg_;
        auto const& AL=vumps_AL_; auto const& AR=vumps_AR_;
        auto h1 = vumps_onsite_matrix(vumps_W_,vumps_Dw_,d_g);
        auto pending = vumps_pending_channels(vumps_W_,vumps_Dw_,d_g);
        Cplx phase = std::exp(Cplx(0.0,1.0)*k);
        // Both solves below share one resolvent, itself shared with every
        // other application of H_eff(k) at this momentum -- see
        // vumps_exc_resolvents. Its own transfer tensor is the identity/
        // no-operator mixed transfer the environment already holds
        // (vumps_E_RL_), which is the same array this used to rebuild
        // per application.
        vumps_exc_resolvents(k);
        auto const& resolve = vumps_exc_resolvent_L_;
        auto E_RL = [&](std::vector<Cplx> const& M){ return vx_op_transfer_matrix(AR,D,d_g,AL,true,M); };
        auto E_B  = [&](std::vector<Cplx> const& M){ return vx_op_transfer_matrix(B,D,d_g,AL,true,M); };
        auto E_B_none = vx_op_transfer_matrix(B,D,d_g,AL,false,{});

        auto src_S = vx_apply_transfer_from_left(E_B_none,D,vumps_GLfull_S_);
        std::vector<Cplx> src_S_scaled((size_t)D*D);
        for (int i=0;i<D*D;++i) src_S_scaled[i] = src_S[i]/phase;
        auto G_S = vx_resolvent_solve(resolve,src_S_scaled);

        std::vector<std::vector<Cplx>> G_pending(pending.size());
        for (size_t idx=0; idx<pending.size(); ++idx)
            {
            auto term_bg = vx_apply_transfer_from_left(E_RL(pending[idx].mat_a),D,G_S);
            auto term_src = vx_apply_transfer_from_left(E_B(pending[idx].mat_a),D,vumps_GLfull_S_);
            std::vector<Cplx> sum((size_t)D*D);
            for (int i=0;i<D*D;++i) sum[i] = (term_bg[i]+term_src[i])/phase;
            G_pending[idx] = sum;
            }

        auto rhs_F1 = vx_apply_transfer_from_left(E_RL(h1),D,G_S);
        auto rhs_F2 = vx_apply_transfer_from_left(E_B(h1),D,vumps_GLfull_S_);
        auto rhs_F3 = vx_apply_transfer_from_left(E_B_none,D,vumps_GLfull_F_);
        std::vector<Cplx> rhs_F((size_t)D*D);
        for (int i=0;i<D*D;++i) rhs_F[i] = rhs_F1[i]+rhs_F2[i]+rhs_F3[i];
        for (size_t idx=0; idx<pending.size(); ++idx)
            {
            auto t1 = vx_apply_transfer_from_left(E_RL(pending[idx].mat_b),D,G_pending[idx]);
            auto t2 = vx_apply_transfer_from_left(E_B(pending[idx].mat_b),D,vumps_GLfull_pending_[idx]);
            for (int i=0;i<D*D;++i) rhs_F[i] += t1[i]+t2[i];
            }
        std::vector<Cplx> rhs_F_scaled((size_t)D*D);
        for (int i=0;i<D*D;++i) rhs_F_scaled[i] = rhs_F[i]/phase;
        auto G_F = vx_resolvent_solve(resolve,rhs_F_scaled);

        VumpsChannelMap out; out.S=G_S; out.F=G_F; out.pending=G_pending;
        return out;
        }

    // GBR(k) -- mirror of vumps_build_GBL (MPSKit's own rBs) -- C++
    // analogue of pyitensor idmrg_excitations._build_GBR (note the
    // recursion MULTIPLIES by phase here, where GBL's own DIVIDES --
    // confirmed against MPSKit's own source not to be a typo, see that
    // function's own docstring).
    VumpsChannelMap
    vumps_build_GBR(double k, std::vector<Cplx> const& B) const
        {
        int D=vumps_D_, d_g=vumps_dg_;
        auto const& AL=vumps_AL_; auto const& AR=vumps_AR_;
        auto h1 = vumps_onsite_matrix(vumps_W_,vumps_Dw_,d_g);
        auto pending = vumps_pending_channels(vumps_W_,vumps_Dw_,d_g);
        Cplx phase = std::exp(Cplx(0.0,1.0)*k);
        // The mirror of vumps_build_GBL's own shared resolvent -- see
        // that function and vumps_exc_resolvents.
        vumps_exc_resolvents(k);
        auto const& resolve = vumps_exc_resolvent_R_;
        auto E_LR = [&](std::vector<Cplx> const& M){ return vx_op_transfer_matrix(AL,D,d_g,AR,true,M); };
        auto E_B  = [&](std::vector<Cplx> const& M){ return vx_op_transfer_matrix(B,D,d_g,AR,true,M); };
        auto E_B_none = vx_op_transfer_matrix(B,D,d_g,AR,false,{});

        auto src_F = vx_apply_transfer(E_B_none,D,vumps_GRfull_F_);
        std::vector<Cplx> src_F_scaled((size_t)D*D);
        for (int i=0;i<D*D;++i) src_F_scaled[i] = src_F[i]*phase;
        auto G_F = vx_resolvent_solve(resolve,src_F_scaled);

        std::vector<std::vector<Cplx>> G_pending(pending.size());
        for (size_t idx=0; idx<pending.size(); ++idx)
            {
            auto term_bg = vx_apply_transfer(E_LR(pending[idx].mat_b),D,G_F);
            auto term_src = vx_apply_transfer(E_B(pending[idx].mat_b),D,vumps_GRfull_F_);
            std::vector<Cplx> sum((size_t)D*D);
            for (int i=0;i<D*D;++i) sum[i] = (term_bg[i]+term_src[i])*phase;
            G_pending[idx] = sum;
            }

        auto rhs_S1 = vx_apply_transfer(E_LR(h1),D,G_F);
        auto rhs_S2 = vx_apply_transfer(E_B(h1),D,vumps_GRfull_F_);
        auto rhs_S3 = vx_apply_transfer(E_B_none,D,vumps_GRfull_S_);
        std::vector<Cplx> rhs_S((size_t)D*D);
        for (int i=0;i<D*D;++i) rhs_S[i] = rhs_S1[i]+rhs_S2[i]+rhs_S3[i];
        for (size_t idx=0; idx<pending.size(); ++idx)
            {
            auto t1 = vx_apply_transfer(E_LR(pending[idx].mat_a),D,G_pending[idx]);
            auto t2 = vx_apply_transfer(E_B(pending[idx].mat_a),D,vumps_GRfull_pending_[idx]);
            for (int i=0;i<D*D;++i) rhs_S[i] += t1[i]+t2[i];
            }
        std::vector<Cplx> rhs_S_scaled((size_t)D*D);
        for (int i=0;i<D*D;++i) rhs_S_scaled[i] = rhs_S[i]*phase;
        auto G_S = vx_resolvent_solve(resolve,rhs_S_scaled);

        VumpsChannelMap out; out.F=G_F; out.S=G_S; out.pending=G_pending;
        return out;
        }

    // H_eff(k)[X] -- the momentum-dependent effective Hamiltonian acting
    // on a tangent-space parameter X ((Dx,D) flat, Dx=D*(d_g-1)) -- C++
    // analogue of pyitensor idmrg_excitations._h_eff_action (exactly the
    // 3 terms that function's own docstring/this file's own
    // vumps_excitation_energies doc comment describe).
    std::vector<Cplx>
    vumps_h_eff_action(double k, std::vector<Cplx> const& X) const
        {
        int D=vumps_D_, d_g=vumps_dg_;
        int Dgd = D*d_g, Dx = Dgd-D;
        std::vector<Cplx> B((size_t)Dgd*D,Cplx(0,0));
        for (int i=0;i<Dgd;++i)
        for (int r=0;r<D;++r)
            {
            Cplx acc(0,0);
            for (int j=0;j<Dx;++j) acc += vumps_VL_[i*Dx+j]*X[j*D+r];
            B[i*D+r] = acc;
            }

        auto h1 = vumps_onsite_matrix(vumps_W_,vumps_Dw_,d_g);
        auto pending = vumps_pending_channels(vumps_W_,vumps_Dw_,d_g);

        auto Y = vumps_full_channel_contraction(
            vumps_GLfull_S_,vumps_GLfull_F_,vumps_GLfull_pending_, B,D,d_g,
            vumps_GRfull_S_,vumps_GRfull_F_,vumps_GRfull_pending_, h1,pending);

        auto GBL = vumps_build_GBL(k,B);
        auto t2 = vumps_full_channel_contraction(
            GBL.S,GBL.F,GBL.pending, AR_ref(),D,d_g,
            vumps_GRfull_S_,vumps_GRfull_F_,vumps_GRfull_pending_, h1,pending);
        for (size_t i=0;i<Y.size();++i) Y[i]+=t2[i];

        auto GBR = vumps_build_GBR(k,B);
        auto t3 = vumps_full_channel_contraction(
            vumps_GLfull_S_,vumps_GLfull_F_,vumps_GLfull_pending_, AL_ref(),D,d_g,
            GBR.S,GBR.F,GBR.pending, h1,pending);
        for (size_t i=0;i<Y.size();++i) Y[i]+=t3[i];

        // Y is (D,d_g,D) flat, already == (D*d_g,D) row-major -- project
        // via V_L^dagger @ Y.
        std::vector<Cplx> out((size_t)Dx*D,Cplx(0,0));
        for (int j=0;j<Dx;++j)
        for (int r=0;r<D;++r)
            {
            Cplx acc(0,0);
            for (int i=0;i<Dgd;++i) acc += std::conj(vumps_VL_[i*Dx+j])*Y[i*D+r];
            out[j*D+r] = acc;
            }
        return out;
        }

    std::vector<Cplx> const& AL_ref() const { return vumps_AL_; }
    std::vector<Cplx> const& AR_ref() const { return vumps_AR_; }

    // Dense (Dx*D)x(Dx*D) matrix representing H_eff(k).
    std::vector<Cplx>
    vumps_build_h_eff_dense(double k) const
        {
        int D=vumps_D_, d_g=vumps_dg_;
        int Dx = D*(d_g-1);
        int n = Dx*D;
        std::vector<Cplx> H((size_t)n*n,Cplx(0,0));
        std::vector<Cplx> e(n,Cplx(0,0));
        for (int j=0;j<n;++j)
            {
            e[j]=Cplx(1,0);
            auto col = vumps_h_eff_action(k,e);
            for (int i=0;i<n;++i) H[i*n+j]=col[i];
            e[j]=Cplx(0,0);
            }
        return H;
        }

    // Flat, order-preserving (de)serialization of a rank-4 ITensor over
    // (i0,i1,i2,i3) -- used solely to warm-start idmrg_local_solve's
    // Arnoldi search from the *previous* macro-iteration's own converged
    // local ground vector at the same mstep position, mirroring
    // pyitensor's own idmrg.py _local_two_site_solve x0_warm mechanism
    // (see idmrg_local_solve's own comment for why this is not cosmetic).
    // Real ITensor v3 Index objects have no cross-macro-iteration identity
    // to reuse directly (HL_ket/HR_ket are freshly minted every
    // micro-step, see this method's own new_bond_u/new_bond_v), so --
    // exactly like pyitensor's own flat NumPy array, reused there purely
    // by size, not Index/object identity -- the warm-start vector is
    // threaded through as a plain std::vector<Cplx>, positionally aligned
    // to (i0,i1,i2,i3)'s own dims, and re-attached to whatever fresh
    // Index objects the *next* macro-iteration mints. eltC/. set() (not
    // raw storage access) are used deliberately, since an ITensor's
    // internal dense-array layout is not guaranteed to already match the
    // (i0,i1,i2,i3) order requested here (e.g. after the noPrime()/
    // replaceInds() calls in idmrg_local_solve's own matvec).
    static std::vector<Cplx>
    idmrg_tensor_to_flat4(ITensor const& T, Index const& i0, Index const& i1,
                           Index const& i2, Index const& i3)
        {
        int d0=dim(i0), d1=dim(i1), d2=dim(i2), d3=dim(i3);
        std::vector<Cplx> out((size_t)d0*d1*d2*d3);
        size_t idx=0;
        for (int a=1;a<=d0;++a)
        for (int b=1;b<=d1;++b)
        for (int c=1;c<=d2;++c)
        for (int e=1;e<=d3;++e)
            out[idx++] = eltC(T,i0(a),i1(b),i2(c),i3(e));
        return out;
        }

    static ITensor
    idmrg_flat4_to_tensor(std::vector<Cplx> const& flat, Index const& i0,
                           Index const& i1, Index const& i2, Index const& i3)
        {
        ITensor T(i0,i1,i2,i3);
        int d0=dim(i0), d1=dim(i1), d2=dim(i2), d3=dim(i3);
        size_t idx=0;
        for (int a=1;a<=d0;++a)
        for (int b=1;b<=d1;++b)
        for (int c=1;c<=d2;++c)
        for (int e=1;e<=d3;++e)
            {
            Cplx v = flat[idx++];
            if (v != Cplx(0,0)) T.set({i0(a),i1(b),i2(c),i3(e)},v);
            }
        return T;
        }

    // (chi_l,d,chi_r) dense row-major array for one of svd()'s own factors,
    // whose left (for U) or right (for V) bond may be absent entirely at
    // the very first micro-steps -- a missing bond becomes a length-1 axis,
    // exactly as pyitensor/idmrg.py's own _u_array_lpr/_v_array_lpr insert
    // one by reshape. Kept separate from idmrg_tensor_to_lpr_array (which
    // requires all three Index objects to exist) for that reason alone.
    static std::vector<Cplx>
    idmrg_svd_factor_lpr(ITensor const& T, Index const& left, bool have_left,
                          Index const& phys, Index const& right, bool have_right)
        {
        int d = dim(phys);
        int chi_l = have_left ? dim(left) : 1;
        int chi_r = have_right ? dim(right) : 1;
        std::vector<Cplx> out((size_t)chi_l*d*chi_r,Cplx(0,0));
        for (int l=1;l<=chi_l;++l)
        for (int s=1;s<=d;++s)
        for (int r=1;r<=chi_r;++r)
            {
            Cplx v(0,0);
            if (have_left && have_right) v = eltC(T,left(l),phys(s),right(r));
            else if (have_left)          v = eltC(T,left(l),phys(s));
            else if (have_right)         v = eltC(T,phys(s),right(r));
            else                         v = eltC(T,phys(s));
            out[((size_t)(l-1)*d+(s-1))*chi_r+(r-1)] = v;
            }
        return out;
        }

    // Relative floor below which a previous micro-step's singular value is
    // treated as zero (its inverse set to 0) when building the wavefunction
    // prediction or the theta unit cell -- the direct analogue of ITensor's
    // own iDMRG `InverseCut` argument (detail::PseudoInvert, default 1e-8,
    // applied to the pseudo-inverted center matrix in
    // mpscpp2/ITensor/itensor/mps/idmrg.h), and the same constant
    // pyitensor/idmrg.py carries as _PREDICTION_INVERSE_CUT. Taken relative
    // to the largest singular value, since svd() here returns raw
    // (un-normalized) singular values.
    static constexpr double idmrg_inverse_cut_ = 1e-8;

    // lam^-1 with everything at or below idmrg_inverse_cut_*max(lam) sent
    // to 0 -- shared by idmrg_wavefunction_prediction and idmrg_theta_cell.
    static std::vector<double>
    idmrg_pseudo_inverse(std::vector<double> const& lam)
        {
        double top = 0.0;
        for (double v : lam) top = std::max(top,v);
        double floor = idmrg_inverse_cut_*top;
        std::vector<double> out(lam.size(),0.0);
        for (size_t i=0;i<lam.size();++i)
            if (lam[i] > floor) out[i] = 1.0/lam[i];
        return out;
        }

    // McCulloch's iDMRG wavefunction prediction: the trial two-site tensor
    // for the *next* micro-step, built from the previous micro-step's own
    // SVD factors, in that step's own bond bases -- C++ port of
    // pyitensor/idmrg.py's _wavefunction_prediction, see that function's
    // own docstring for the derivation:
    //
    //     theta = lambda_k . B_k . lambda_{k-1}^-1 . A_k . lambda_k
    //
    // with A_k=U, B_k=V, lambda_k=S from micro-step k's own SVD. This is
    // not a heuristic warm start but the exact translation of the converged
    // state into the new step's enlarged bases, and it is what makes
    // successive macro-iterations gauge-compatible (the ingredient this
    // port was missing entirely -- see idmrg_ground_state's own comment).
    // Note the swap: the previous step's right-canonical V supplies the new
    // LEFT physical slot and its left-canonical U the new RIGHT one (the
    // reference implementation's own swapUnitCells, idmrg.h), which lines
    // the sublattice labels up for n_uc<=2 and would not for n_uc>=3.
    //
    // Returns the flat vector positionally aligned to
    // (HL_ket,phys_L,phys_R,HR_ket) -- idmrg_tensor_to_flat4's own layout,
    // hence directly usable as idmrg_local_solve's `warm` argument -- or an
    // empty vector when the previous step's shapes don't line up with the
    // current local problem (the early micro-steps, and while the bond
    // dimension is still growing).
    static std::vector<Cplx>
    idmrg_wavefunction_prediction(std::vector<double> const& s_last,
                                   std::vector<Cplx> const& V_last, int Vl, int Vd, int Vr,
                                   std::vector<double> const& s_prev,
                                   std::vector<Cplx> const& U_last, int Ul, int Ud, int Ur,
                                   int shape0, int shape1, int shape2, int shape3)
        {
        int ns_last = (int)s_last.size(), ns_prev = (int)s_prev.size();
        if (Vr != ns_prev || Ul != ns_prev) return {};
        if (Vl != ns_last || Ur != ns_last) return {};
        if (shape0 != ns_last || shape1 != Vd || shape2 != Ud || shape3 != ns_last)
            return {};
        auto s_inv = idmrg_pseudo_inverse(s_prev);
        std::vector<Cplx> theta((size_t)ns_last*Vd*Ud*ns_last,Cplx(0,0));
        double norm2 = 0.0;
        for (int i=0;i<ns_last;++i)
        for (int s=0;s<Vd;++s)
        for (int r=0;r<Ud;++r)
        for (int j=0;j<ns_last;++j)
            {
            Cplx acc(0,0);
            for (int b=0;b<ns_prev;++b)
                acc += V_last[((size_t)i*Vd+s)*Vr+b]*s_inv[b]*U_last[((size_t)b*Ud+r)*Ur+j];
            acc *= s_last[i]*s_last[j];
            theta[(((size_t)i*Vd+s)*Ud+r)*ns_last+j] = acc;
            norm2 += std::norm(acc);
            }
        double norm = std::sqrt(norm2);
        if (!std::isfinite(norm) || norm == 0.0) return {};
        for (auto & v : theta) v /= norm;
        return theta;
        }

    // The gauge-consistent two-site unit cell, extracted from ONE
    // micro-step's own solved theta -- C++ port of pyitensor/idmrg.py's
    // _theta_cell. See that function's own docstring for why the
    // per-micro-step idmrg_U_ chain (whose two ends live in bond bases
    // minted by *different* micro-steps) cannot be tiled instead, and for
    // the measured size of the error that mistake produces.
    //
    // Writing theta in Vidal form
    // theta = lambda_o . Gamma_L . lambda_c . Gamma_R . lambda_o, its SVD
    // gives U = lambda_o.Gamma_L and S.V = lambda_c.Gamma_R.lambda_o, so
    // the two left-canonical site tensors are A_1 = U and
    // A_2 = S . V . lambda_o^-1, with lambda_o (`lam_outer`) the Schmidt
    // values on theta's own outer bond -- i.e. the *previous* micro-step's
    // center matrix, the same one idmrg_wavefunction_prediction inverts.
    // A_2's right bond is then back in A_1's left basis, so the cell tiles.
    //
    // Returns false (leaving a1/a2 untouched) if the shapes don't line up.
    static bool
    idmrg_theta_cell(std::vector<Cplx> const& U_lpr, int Ul, int Ud, int Ur,
                      std::vector<double> const& svals,
                      std::vector<Cplx> const& V_lpr, int Vl, int Vd, int Vr,
                      std::vector<double> const& lam_outer,
                      std::vector<Cplx>& a1, std::vector<Cplx>& a2)
        {
        if (Vr != (int)lam_outer.size() || Vr != Ul) return false;
        if (Vl != (int)svals.size()) return false;
        auto lam_inv = idmrg_pseudo_inverse(lam_outer);
        a1 = U_lpr;
        a2.assign((size_t)Vl*Vd*Vr,Cplx(0,0));
        for (int l=0;l<Vl;++l)
        for (int p=0;p<Vd;++p)
        for (int r=0;r<Vr;++r)
            a2[((size_t)l*Vd+p)*Vr+r] = V_lpr[((size_t)l*Vd+p)*Vr+r]*svals[l]*lam_inv[r];
        (void)Ud; (void)Ur;
        return true;
        }

    // env[dst_chan] -= shift * env[src_chan] along env's own mpo axis --
    // C++ port of pyitensor/idmrg.py's _subtract_energy_baseline, itself
    // this algorithm's equivalent of the reference implementation's
    // HL += -energy*IL (mpscpp2/ITensor/itensor/mps/idmrg.h).
    //
    // No separate identity environment has to be accumulated for it: the
    // automaton's channel space already carries one, since chans[p] is
    // [S, F] + pending and a growing environment's S/F components *are* the
    // identity and energy accumulations respectively (hence HL[F] -= e*HL[S]
    // on the left, and the mirrored HR[S] -= e*HR[F] on the right). Channel
    // indices here are 0-based, ITensor's own are 1-based, hence the +1.
    //
    // Subtracting a per-site baseline keeps the superblock eigenvalue
    // bounded instead of growing like 2*n_uc*k*e0 -- which matters because
    // the Arnoldi solve stops on a *relative* criterion, so the absolute
    // error in the eigenvalue (and so in the finite-difference energy
    // density) otherwise grows linearly with the macro-iteration count.
    static ITensor
    idmrg_subtract_energy_baseline(ITensor const& env, Index const& mpo_idx,
                                    int dst_chan, int src_chan, double shift)
        {
        ITensor src = env*setElt(mpo_idx(src_chan+1)); // mpo axis projected onto src_chan
        return env - shift*(src*setElt(mpo_idx(dst_chan+1)));
        }

    // White's density-matrix perturbation for one side of this micro-step's
    // two-site wavefunction -- C++ port of pyitensor/idmrg.py's own
    // _noise_perturbed_split, itself modelled on ITensor's LocalOp::deltaRho
    // (mpscpp3/ITensor/itensor/mps/localop.h), including its Hermitization
    // and trace normalization.
    //
    // Returns the CONJUGATE eigenvectors of  rho + noise * drho  as an
    // isometry from `group` onto a fresh bond Index (diagHermitian's own
    // convention, M == dag(U)*D*prime(U)), truncated by (cutoff, maxdim), where
    //     rho  = tr_other |theta><theta|
    //     drho = (env . theta . W)(env . theta . W)^dag
    // with the MPO's own crossing index left OPEN in drho, so contracting it
    // is precisely White's sum over channels. See _noise_perturbed_split's
    // docstring for why this is needed at all (a product state is an exact
    // fixed point of the growth loop that no amount of solver refinement can
    // escape) and why the channels, not H itself, are what opens new
    // directions.
    struct NoisyIso { ITensor U; Index bond; std::vector<double> svals; double purity; };

    NoisyIso
    idmrg_noisy_isometry(ITensor const& theta, std::vector<Index> const& group,
                          ITensor const& env, Index env_bra, Index env_ket,
                          bool have_env, ITensor const& W,
                          double noise, double cutoff, int maxdim) const
        {
        auto [cmb,ci] = combiner(IndexSet(group),{"Tags","cmb"});
        ITensor thetac = cmb*theta;
        ITensor rho = thetac*dag(prime(thetac,ci));
        // Trace-normalize before adding, so `noise` is a pure relative weight
        // regardless of theta's own normalization.
        Cplx trc = eltC(rho*delta(dag(ci),prime(ci)));
        if (std::abs(trc) > 1e-300) rho /= trc.real();
        // Purity of the NOISE-FREE reduced state: exactly 1 for a product
        // state, strictly less for any entangled one. This, not the enriched
        // basis, is what the noise schedule keys on -- see
        // idmrg_ground_state's own comment.
        // tr(rho^2): swapPrime turns rho into its own transpose, so the
        // product contracts BOTH legs at once and lands on the trace.
        double purity = eltC(rho*swapPrime(rho,0,1)).real();
        if (noise > 0.0 && W)
            {
            ITensor t = theta;
            if (have_env && env)
                {
                t *= env;
                t = replaceInds(t,{env_bra},{env_ket});
                }
            t *= W;
            t.noPrime();
            ITensor drho = cmb*t;
            drho = drho*dag(prime(drho,ci));
            // "Expedient to ensure drho is Hermitian", as ITensor's own
            // deltaRho puts it.
            drho = drho + dag(swapPrime(drho,0,1));
            drho /= 2.0;
            Cplx trd = eltC(drho*delta(dag(ci),prime(ci)));
            if (std::abs(trd) > 1e-16) { drho /= trd.real(); rho += noise*drho; }
            }
        ITensor Uc,D;
        diagHermitian(rho,Uc,D);
        Index dc = commonIndex(Uc,D);
        // diagHermitian does not truncate: sort descending and keep by the
        // same (cutoff, maxdim) rule svd() would have applied, with the
        // cutoff taken on the discarded WEIGHT so numerically-zero
        // directions are never retained.
        int n = dim(dc);
        std::vector<std::pair<double,int>> ev;
        for (int k=1;k<=n;++k) ev.push_back({eltC(D,dc(k),prime(dc)(k)).real(),k});
        std::sort(ev.begin(),ev.end(),
                   [](auto const& a, auto const& b){ return a.first > b.first; });
        double total = 0.0;
        for (auto const& e : ev) total += std::max(e.first,0.0);
        int keep = 0; double discarded = 0.0;
        for (int k=n-1;k>=0;--k)
            {
            double w = std::max(ev[k].first,0.0);
            if (total > 0.0 && (discarded+w)/total > cutoff) { keep = k+1; break; }
            discarded += w;
            }
        if (keep < 1) keep = 1;
        if (maxdim > 0 && keep > maxdim) keep = maxdim;
        Index nb(keep,TagSet("Link"));
        ITensor Uk(ci,nb);
        std::vector<double> svals(keep,0.0);
        for (int k=0;k<keep;++k)
            {
            for (int i=1;i<=dim(ci);++i)
                Uk.set(ci(i),nb(k+1),eltC(Uc,ci(i),dc(ev[k].second)));
            svals[k] = std::sqrt(std::max(ev[k].first,0.0));
            }
        return {dag(cmb)*Uk,nb,svals,purity};
        }

    // One micro-step's local ground-state solve: the effective 2-site
    // Hamiltonian sandwiched by (HL, W_pL, W_pR, HR), diagonalized via
    // arnoldi_smallest_real(..., Sel::SR) (the smallest-real-part Ritz
    // value of a Hermitian operator *is* its ground state, so the
    // existing non-Hermitian-capable Arnoldi engine already used by
    // nhdmrg_one_sweep above is reused directly rather than writing a
    // second, Hermitian-only Krylov solver) -- matches idmrg.py's own
    // _local_two_site_solve (kernels.make_matvec + dmrg._lanczos_ground_state),
    // but ITensor's own operator* already does all the index-matching
    // contraction that Python's kernels.py has to hand-roll. U and V
    // are returned *without* S (the singular values are discarded): HL/HR
    // are block operators built by a similarity transform through U (or
    // V) alone, exactly idmrg.py's own convention -- see that function's
    // own extensive comment on why absorbing sqrt(S) into both sides
    // instead is wrong (confirmed there against independent ED).
    //
    // `warm`: the previous macro-iteration's own converged local ground
    // vector at this same mstep position (idmrg_tensor_to_flat4's own
    // output, positionally aligned to (HL_ket,phys_L,phys_R,HR_ket)), or
    // empty for "no warm start available yet" (the very first-ever
    // micro-step, before bond dimension has saturated, or any macro-
    // iteration whose local Hilbert space dimension changed since the
    // stored vector was produced -- checked via a plain size comparison
    // below). Used as the Arnoldi start vector whenever both HL_ket/
    // HR_ket are present and the size matches; a fresh random vector
    // (randomITensorC) otherwise. This was, until now, ALWAYS a fresh
    // random vector regardless of `warm` -- a real, confirmed-elsewhere
    // gap relative to pyitensor/idmrg.py's own x0_warm mechanism (see that
    // function's own docstring): an always-random local solve lets
    // Arnoldi land on an arbitrary member of a (near-)degenerate local
    // ground manifold every macro-iteration (routine for gapless/
    // SU(2)-symmetric models) -- the reported *energy* still converges
    // fine (a degenerate manifold shares one eigenvalue), but the
    // converged idmrg_U_/idmrg_HL_/idmrg_HR_ snapshot this Chain stores
    // (consumed by td_dynamical_correlator_window's own IBC window
    // construction) keeps jumping between different members of that
    // manifold instead of settling into one self-consistent,
    // translationally-invariant state -- exactly the bug idmrg.py's own
    // x0_warm fix was written to avoid, not yet ported to this backend
    // despite this method's own surrounding comments describing this file
    // as "a line-for-line translation ... specifically to avoid
    // reintroducing bugs that were already found and fixed" in idmrg.py.
    std::tuple<double,ITensor,ITensor,Index,Index,std::vector<Cplx>,
                std::vector<double>,ITensor,double>
    idmrg_local_solve(ITensor const& HL, ITensor const& W_pL, Index phys_L,
                       ITensor const& W_pR, Index phys_R, ITensor const& HR,
                       Index HL_bra, Index HL_ket, bool have_HL_ket,
                       Index HR_bra, Index HR_ket, bool have_HR_ket,
                       double cutoff, int maxdim, int krylovdim, int restarts,
                       std::vector<Cplx> const& warm, double noise) const
        {
        std::vector<Index> order_in;
        if (have_HL_ket) order_in.push_back(HL_ket);
        order_in.push_back(phys_L);
        order_in.push_back(phys_R);
        if (have_HR_ket) order_in.push_back(HR_ket);
        size_t dim_in = 1;
        for (auto const& ind : order_in) dim_in *= (size_t)dim(ind);
        ITensor x0;
        if (have_HL_ket && have_HR_ket && warm.size()==dim_in)
            {
            x0 = idmrg_flat4_to_tensor(warm,HL_ket,phys_L,phys_R,HR_ket);
            if (noise > 0.0)
                {
                // Perturbing the START VECTOR is the other half of the
                // noise, and on the product-state trap it is the half that
                // does the work. Enlarging the basis (the density-matrix
                // term in idmrg_noisy_isometry) is necessary but NOT
                // sufficient: a product state like the vacuum is an exact
                // eigenstate of the FULL Hamiltonian, so it stays an exact
                // eigenvector of the local effective Hamiltonian in any
                // basis, however enriched -- and a Krylov solve started
                // exactly on an eigenvector breaks down on its first step
                // and hands the same vector straight back. Confirmed on the
                // Python side, where the density-matrix term alone grew chi
                // away from 1 and still left the energy identically 0 for
                // every macro-iteration. sqrt(noise) so the perturbation's
                // WEIGHT is O(noise), matching the density-matrix term.
                double nx = norm(x0);
                if (nx > 0.0)
                    {
                    ITensor kick = randomITensorC(IndexSet(order_in));
                    double nk = norm(kick);
                    if (nk > 0.0) x0 = x0/nx + (std::sqrt(noise)/nk)*kick;
                    }
                }
            }
        else
            x0 = randomITensorC(IndexSet(order_in));

        // matvec must be an endomorphism on v's own index space (same
        // indices in and out) for arnoldi_smallest_real's own inner
        // products (dag(V.at(i))*w) to reduce to a scalar -- true for
        // nhdmrg_one_sweep's own apply_proj only because its psil/psir
        // *share* link-index identities by construction (bra vs ket
        // there is a *temporary* prime distinction within one
        // computation, undone by noPrime()); HL's/HR's own bra Index
        // (minted via sim(), not prime(), in idmrg_extend_HL/HR below)
        // is a *permanently* distinct object from their own ket Index,
        // so noPrime() alone does not reconcile the physical-leg
        // "out"->"in" relabeling with the link-leg "bra"->"ket" one --
        // do the latter explicitly.
        auto matvec = [&](ITensor v) -> ITensor
            {
            if (HL) v *= HL;
            v *= W_pL;
            v *= W_pR;
            if (HR) v *= HR;
            v.noPrime();
            if (have_HL_ket) v = replaceInds(v,{HL_bra},{HL_ket});
            if (have_HR_ket) v = replaceInds(v,{HR_bra},{HR_ket});
            return v;
            };

        // early_tol=1e-10 matches arnoldi_smallest_real's own hardcoded
        // between-restart residual tolerance exactly (see its early_tol
        // parameter comment) -- this doesn't loosen the convergence this
        // local solve accepts, it just detects that same criterion as
        // soon as it's met instead of only after paying for a full
        // krylovdim-size Krylov subspace every time.
        auto result = arnoldi_smallest_real(matvec,x0,krylovdim,restarts,
                                             Sel::SR,Cplx(0,0),1e-10);
        double energy = result.first.real();
        ITensor theta = result.second;

        std::vector<Cplx> theta_flat;
        if (have_HL_ket && have_HR_ket)
            theta_flat = idmrg_tensor_to_flat4(theta,HL_ket,phys_L,phys_R,HR_ket);

        std::vector<Index> left_inds;
        if (have_HL_ket) left_inds.push_back(HL_ket);
        left_inds.push_back(phys_L);
        ITensor U,S,V;
        Index new_bond_u, new_bond_v;
        std::vector<double> noisy_svals;
        double purity = 1.0;
        if (noise > 0.0)
            {
            // White's density-matrix perturbation instead of a plain SVD --
            // see idmrg_noisy_isometry's own comment. U and V come from two
            // INDEPENDENTLY perturbed density matrices (this loop extends
            // HL and HR in the same micro-step, unlike a finite sweep which
            // only ever needs one direction), so they are no longer an SVD
            // pair of theta -- which nothing here requires: extend_HL and
            // extend_HR each transform through one factor alone, and the two
            // bonds have always been independent.
            std::vector<Index> right_inds;
            right_inds.push_back(phys_R);
            if (have_HR_ket) right_inds.push_back(HR_ket);
            auto L = idmrg_noisy_isometry(theta,left_inds,HL,HL_bra,HL_ket,
                                           have_HL_ket,W_pL,noise,cutoff,maxdim);
            auto R = idmrg_noisy_isometry(theta,right_inds,HR,HR_bra,HR_ket,
                                           have_HR_ket,W_pR,noise,cutoff,maxdim);
            // Both factors are the eigenvectors themselves, as U and V of
            // theta = U*S*V are, and idmrg_noisy_isometry returns their
            // conjugates.
            U = dag(L.U); new_bond_u = L.bond;
            V = dag(R.U); new_bond_v = R.bond;
            noisy_svals = L.svals;
            purity = L.purity;
            }
        else
            {
            std::tie(U,S,V) = svd(theta,IndexSet(left_inds),{"Cutoff",cutoff,"MaxDim",maxdim});
            new_bond_u = commonIndex(U,S);
            new_bond_v = commonIndex(S,V);
            }
        // The singular values themselves -- discarded by the growth loop's
        // own HL/HR extension (see this method's own comment above), but
        // needed verbatim by McCulloch's wavefunction prediction and by the
        // gauge-consistent unit-cell extraction (idmrg_wavefunction_prediction/
        // idmrg_theta_cell), both of which work in Vidal's Gamma/lambda form.
        // C++ analogue of pyitensor/idmrg.py's own _svd_singular_values.
        std::vector<double> svals;
        if (noise > 0.0)
            svals = noisy_svals;   // sqrt of rho's retained eigenvalues
        else
            {
            svals.assign((size_t)dim(new_bond_u),0.0);
            for (int k=1;k<=dim(new_bond_u);++k)
                svals[k-1] = eltC(S,new_bond_u(k),new_bond_v(k)).real();
            }
        if (noise <= 0.0)
            {
            // Same purity the noisy branch reports, read off the Schmidt
            // values the SVD already produced.
            double tot=0.0, sq=0.0;
            for (double sv : svals) { double w=sv*sv; tot+=w; sq+=w*w; }
            purity = (tot>0.0) ? sq/(tot*tot) : 1.0;
            }
        return {energy,U,V,new_bond_u,new_bond_v,theta_flat,svals,theta,purity};
        }

    // Absorb the newly-solved left-canonical site tensor U into HL, using
    // MPO tensor W_p for the sublattice just absorbed -- the C++ analogue
    // of idmrg.py's _extend_HL, but using ITensor's own operator*
    // (automatic index-matching contraction) instead of Python's
    // contract_many()+manual bra-Index substitution. left_ket_old is U's
    // own link toward the *existing* HL (only used if have_left_ket_old);
    // right_ket_new is U's own freshly-minted link away from HL (always
    // present). Returns (new_HL, new_HL_bra) where new_HL_bra is
    // right_ket_new's own bra-side counterpart, to be threaded into the
    // *next* call.
    std::pair<ITensor,Index>
    idmrg_extend_HL(ITensor const& HL, Index HL_bra, bool have_HL,
                     ITensor const& W_p, ITensor const& U,
                     Index left_ket_old, bool have_left_ket_old,
                     Index right_ket_new) const
        {
        // See arnoldi_smallest_real's own comment on this static.
        static const TagSet site_tag("Site");
        Index right_bra_new = sim(right_ket_new);
        ITensor bra_piece = dag(prime(U,site_tag));
        if (have_left_ket_old)
            bra_piece = replaceInds(bra_piece,{left_ket_old},{HL_bra});
        bra_piece = replaceInds(bra_piece,{right_ket_new},{right_bra_new});
        // Contraction order matters here even though the result doesn't:
        // U (and, before the replaceInds calls above, bra_piece) still
        // carries its own un-renamed copies of left_ket_old/right_ket_new,
        // which only cancel once HL itself is multiplied in (HL is the
        // only piece sharing HL_bra/HL_mpo/left_ket_old all at once). The
        // naive left-to-right "bra_piece*W_p*U" order defers that
        // cancellation to the very last step, so the (bra_piece*W_p)*U
        // contraction shares only the physical index (dim d) and produces
        // a huge near-outer-product intermediate carrying every one of
        // HL_bra/HL_ket_old/right_bra_new/right_ket_new's own maxdim-sized
        // legs at once (maxdim^4 elements) before immediately collapsing
        // back down to a small rank-3 result -- confirmed by profiling:
        // this was >90% of the C++ port's total iDMRG runtime before this
        // fix. Contracting HL in first keeps every intermediate rank<=4
        // and small throughout, matching the same, correct answer.
        ITensor new_HL;
        if (have_HL) new_HL = (HL * bra_piece) * W_p * U;
        else new_HL = bra_piece * W_p * U;
        return {new_HL,right_bra_new};
        }

    // Mirror of idmrg_extend_HL: V (the newly-solved right-canonical site
    // tensor) is absorbed into HR by prepending it on HR's left.
    std::pair<ITensor,Index>
    idmrg_extend_HR(ITensor const& HR, Index HR_bra, bool have_HR,
                     ITensor const& W_p, ITensor const& V,
                     Index right_ket_old, bool have_right_ket_old,
                     Index left_ket_new) const
        {
        // See idmrg_extend_HL's own comment on this static.
        static const TagSet site_tag("Site");
        Index left_bra_new = sim(left_ket_new);
        ITensor bra_piece = dag(prime(V,site_tag));
        if (have_right_ket_old)
            bra_piece = replaceInds(bra_piece,{right_ket_old},{HR_bra});
        bra_piece = replaceInds(bra_piece,{left_ket_new},{left_bra_new});
        // Same contraction-order fix as idmrg_extend_HL above (see its own
        // comment for the full derivation): contract HR in first so every
        // intermediate stays small instead of forming a maxdim^4-sized
        // near-outer-product that only collapses on the last multiply.
        ITensor new_HR;
        if (have_HR) new_HR = (HR * bra_piece) * W_p * V;
        else new_HR = bra_piece * W_p * V;
        return {new_HR,left_bra_new};
        }

    // -- IBC-window real-time dynamical correlator private helpers
    // (Chain::td_dynamical_correlator_window, public, above) --

    // idmrg_HL_/idmrg_HR_'s own "bra" leg is minted via sim() in
    // idmrg_extend_HL/HR (see this file's own idmrg_ground_state comment)
    // -- an independent, freshly-named Index unrelated by construction to
    // the "ket" leg. ITensor's own environment-propagation convention used
    // everywhere else in this codebase (LocalMPO::makeL/makeR's own
    // `dag(prime(psi(i)))`) instead expects a boundary tensor's own bra
    // leg to be *literally* prime() of its own ket leg -- this one-time
    // relabeling (pure Index substitution, no data movement) converts
    // between the two conventions so idmrg_HL_/idmrg_HR_ can be handed to
    // the ordinary tdvp()/LocalMPO machinery directly. See
    // td_dynamical_correlator_window's own top comment for the derivation
    // of why this is the only adaptation needed.
    static ITensor
    idmrg_relabel_bra_to_prime_ket(ITensor const& H, Index const& bra, Index const& ket)
        {
        if (!H) return H;
        return replaceInds(H,{bra},{prime(ket)});
        }

    // Fresh ITensor for named single-site operator `name` at 0-based
    // sublattice position p0based, built directly over the caller-supplied
    // physical Index `phys` (unprimed=in/ket, prime(phys)=out/bra) rather
    // than sites_.si(p0based+1) -- so it can be applied to a window
    // position's own (freshly minted, see idmrg_build_window) physical
    // Index instead of the original n_uc-site unit cell's. Reuses
    // idmrg_op_dense (below) for the dense matrix elements, same (in,out)
    // convention.
    ITensor
    idmrg_op_itensor(Index const& phys, int p0based, std::string const& name) const
        {
        int d = dim(phys);
        auto M = idmrg_op_dense(p0based,name);
        ITensor T(phys,prime(phys));
        for (int i=1;i<=d;++i)
        for (int j=1;j<=d;++j)
            {
            Cplx v = M[(size_t)(i-1)*d+(j-1)];
            if (v != Cplx(0,0)) T.set({phys(i),prime(phys)(j)},v);
            }
        return T;
        }

    // -- iDMRG static-correlator private helpers (the "ic_" prefix) --
    //
    // Dense, LAPACK-backed port of pyitensor/idmrg.py's own transfer-matrix
    // machinery (_transfer_matrices/_compose/_apply_transfer/
    // _dominant_*_fixed_point/_all_*_fixed_points/_expectation), operating
    // on the gauge-consistent 2-site unit cell idmrg_theta_cell extracts
    // (idmrg_cell_ below) rather than on ITensor objects -- the same
    // design choice, and for the same reasons, as the VUMPS "vx_" helpers
    // above (see IdmrgResult/VumpsResult's own struct comments): the
    // objects here are (chi,d,chi) arrays with chi at most maxm, every
    // contraction is a plain dense matmul, and ITensor's Index identity
    // machinery buys nothing while costing exactly the kind of duplicate-
    // index bookkeeping idmrg_ground_state's own top comment describes.
    //
    // The one thing these cannot borrow from the vx_ helpers is squareness:
    // VUMPS works at a single fixed bond dimension D throughout, whereas
    // the theta cell's two bonds genuinely differ (the outer bond is the
    // environment bond theta was solved against, chi_o; the inner one is
    // its own SVD bond, chi_c = min(chi_o*d_L, d_R*chi_o, maxm)). Every
    // helper below is therefore rectangular-aware, indexed by a `chis`
    // array with chis[k] = cell position k's own LEFT bond dimension and
    // chis[n_cell] = chis[0] (the cell wraps).
    //
    // A transfer tensor for cell position k is stored as the
    // (chis[k]^2, chis[k+1]^2) row-major matrix E[(l,L),(r,R)] --
    // idmrg.py's own einsum('lpr,LpR->lLrR', A, conj(A)) flattened
    // exactly as vx_op_transfer_matrix already flattens its square case,
    // so "compose two sites in a row" is an ordinary matrix product.

    // E for cell tensor A (chi_l,d,chi_r), with operator matrix M
    // ((d,d) row-major, (in,out) convention as idmrg_op_dense returns)
    // optionally applied to the ket side first -- idmrg.py's
    // _op_transfer_mat (M empty = the plain transfer tensor).
    static std::vector<Cplx>
    ic_transfer(std::vector<Cplx> const& A, int chi_l, int d, int chi_r,
                 std::vector<Cplx> const& M)
        {
        std::vector<Cplx> ket = A;
        if (!M.empty())
            {
            ket.assign((size_t)chi_l*d*chi_r,Cplx(0,0));
            for (int l=0;l<chi_l;++l)
            for (int o=0;o<d;++o)
            for (int r=0;r<chi_r;++r)
                {
                Cplx acc(0,0);
                for (int i=0;i<d;++i) acc += M[(size_t)i*d+o]*A[((size_t)l*d+i)*chi_r+r];
                ket[((size_t)l*d+o)*chi_r+r] = acc;
                }
            }
        std::vector<Cplx> E((size_t)chi_l*chi_l*chi_r*chi_r,Cplx(0,0));
        for (int l=0;l<chi_l;++l)
        for (int Lb=0;Lb<chi_l;++Lb)
        for (int r=0;r<chi_r;++r)
        for (int R=0;R<chi_r;++R)
            {
            Cplx acc(0,0);
            for (int p=0;p<d;++p)
                acc += ket[((size_t)l*d+p)*chi_r+r]*std::conj(A[((size_t)Lb*d+p)*chi_r+R]);
            E[((size_t)l*chi_l+Lb)*((size_t)chi_r*chi_r)+((size_t)r*chi_r+R)] = acc;
            }
        return E;
        }

    // One site's transfer tensor applied to a boundary matrix, WITHOUT
    // ever forming the (chi_l^2, chi_r^2) transfer matrix itself:
    //
    //   out[l,L] = sum_{p,r,R} (M^T A)[l,p,r] rho[r,R] conj(A)[L,p,R]
    //
    // A is the cell tensor (chi_l,d,chi_r) row-major; M its (d,d)
    // (in,out)-convention operator matrix (empty = the plain transfer).
    // rho is (chi_r,chi_r), the result (chi_l,chi_l), both row-major.
    //
    // Same quantity ic_matvec(ic_transfer(A,...,M), ..., rho) computes,
    // re-associated: building the transfer tensor costs O(chi^4 d) and
    // applying it another O(chi^4), whereas contracting rho in first makes
    // both halves O(chi^3 d). Exact, not approximate -- only the
    // contraction order changes. Mirrors pyitensor/idmrg.py's own
    // _apply_site_transfer, which is where this was measured first: with
    // the transfer matrix formed per site, this backend's r=1..7 sweep on
    // a maxm=32 chain cost 0.19s against the Python side's 0.0022s, i.e.
    // the "fast" backend was 85x slower at the one thing both had just
    // been optimized for.
    static std::vector<Cplx>
    ic_apply_site_transfer(std::vector<Cplx> const& A, int chi_l, int d, int chi_r,
                            std::vector<Cplx> const& M, std::vector<Cplx> const& rho)
        {
        // Aop[l,o,r] = sum_i M[i,o] A[l,i,r]   (M empty -> Aop = A)
        std::vector<Cplx> Aop;
        if (M.empty()) Aop = A;
        else
            {
            Aop.assign((size_t)chi_l*d*chi_r,Cplx(0,0));
            for (int l=0;l<chi_l;++l)
            for (int o=0;o<d;++o)
            for (int r=0;r<chi_r;++r)
                {
                Cplx acc(0,0);
                for (int i=0;i<d;++i) acc += M[(size_t)i*d+o]*A[((size_t)l*d+i)*chi_r+r];
                Aop[((size_t)l*d+o)*chi_r+r] = acc;
                }
            }
        // tmp[l,p,R] = sum_r Aop[l,p,r] rho[r,R]
        std::vector<Cplx> tmp((size_t)chi_l*d*chi_r,Cplx(0,0));
        for (int l=0;l<chi_l;++l)
        for (int p=0;p<d;++p)
        for (int R=0;R<chi_r;++R)
            {
            Cplx acc(0,0);
            for (int r=0;r<chi_r;++r)
                acc += Aop[((size_t)l*d+p)*chi_r+r]*rho[(size_t)r*chi_r+R];
            tmp[((size_t)l*d+p)*chi_r+R] = acc;
            }
        // out[l,L] = sum_{p,R} tmp[l,p,R] conj(A[L,p,R])
        std::vector<Cplx> out((size_t)chi_l*chi_l,Cplx(0,0));
        for (int l=0;l<chi_l;++l)
        for (int Lb=0;Lb<chi_l;++Lb)
            {
            Cplx acc(0,0);
            for (int p=0;p<d;++p)
            for (int R=0;R<chi_r;++R)
                acc += tmp[((size_t)l*d+p)*chi_r+R]
                        *std::conj(A[((size_t)Lb*d+p)*chi_r+R]);
            out[(size_t)l*chi_l+Lb] = acc;
            }
        return out;
        }

    // Mirror of ic_apply_site_transfer (plain transfer only): a LEFT
    // boundary matrix rho (chi_l,chi_l) pushed forward through one site,
    //
    //   out[r,R] = sum_{l,L,p} rho[l,L] A[l,p,r] conj(A)[L,p,R]
    static std::vector<Cplx>
    ic_apply_site_transfer_from_left(std::vector<Cplx> const& A, int chi_l, int d,
                                      int chi_r, std::vector<Cplx> const& rho)
        {
        // tmp[L,p,r] = sum_l rho[l,L] A[l,p,r]
        std::vector<Cplx> tmp((size_t)chi_l*d*chi_r,Cplx(0,0));
        for (int l=0;l<chi_l;++l)
        for (int Lb=0;Lb<chi_l;++Lb)
            {
            Cplx x = rho[(size_t)l*chi_l+Lb];
            for (int p=0;p<d;++p)
            for (int r=0;r<chi_r;++r)
                tmp[((size_t)Lb*d+p)*chi_r+r] += x*A[((size_t)l*d+p)*chi_r+r];
            }
        // out[r,R] = sum_{L,p} tmp[L,p,r] conj(A[L,p,R])
        std::vector<Cplx> out((size_t)chi_r*chi_r,Cplx(0,0));
        for (int Lb=0;Lb<chi_l;++Lb)
        for (int p=0;p<d;++p)
        for (int r=0;r<chi_r;++r)
            {
            Cplx t = tmp[((size_t)Lb*d+p)*chi_r+r];
            for (int R=0;R<chi_r;++R)
                out[(size_t)r*chi_r+R] += t*std::conj(A[((size_t)Lb*d+p)*chi_r+R]);
            }
        return out;
        }

    // M (m,n) row-major times v (n) -- rectangular counterpart of
    // vx_matvec_row, i.e. idmrg.py's own _apply_transfer.
    static std::vector<Cplx>
    ic_matvec(std::vector<Cplx> const& M, int m, int n, std::vector<Cplx> const& v)
        {
        std::vector<Cplx> out((size_t)m,Cplx(0,0));
        for (int i=0;i<m;++i)
            {
            Cplx acc(0,0);
            for (int j=0;j<n;++j) acc += M[(size_t)i*n+j]*v[j];
            out[i] = acc;
            }
        return out;
        }

    // trace of a flattened (chi,chi) row-major matrix.
    static Cplx
    ic_trace(std::vector<Cplx> const& rho, int chi)
        {
        Cplx tr(0,0);
        for (int i=0;i<chi;++i) tr += rho[(size_t)i*chi+i];
        return tr;
        }

    // The fixed-point functions below take the cell as its site tensors
    // (cell[p] of shape (chis[p],cd[p],chis[p+1])), never as a list of
    // transfer matrices: one of those is 16*chi^4 bytes, 85 MB at chi=48.
    // Same design as pyitensor/idmrg.py's _TransferChain.

    // The full unit-cell transfer matrix T = E_0 @ E_1 @ ... @ E_{n-1},
    // a (chis[0]^2, chis[0]^2) matrix since the cell wraps. Only for the
    // dense eigensolve at chis[0]^2 <= ic_dense_eig_max_.
    static std::vector<Cplx>
    ic_full_transfer(std::vector<std::vector<Cplx>> const& cell,
                      std::vector<int> const& cd, std::vector<int> const& chis)
        {
        int n = (int)cell.size();
        std::vector<Cplx> T = ic_transfer(cell[0],chis[0],cd[0],chis[1],{});
        int rows = chis[0]*chis[0], cols = chis[1]*chis[1];
        for (int p=1;p<n;++p)
            {
            int next = chis[p+1]*chis[p+1];
            T = vx_matmul(T,rows,cols,
                           ic_transfer(cell[p],chis[p],cd[p],chis[p+1],{}),cols,next);
            cols = next;
            }
        return T;
        }

    // Apply the whole unit cell's transfer map to a flat (chis[0]^2)
    // vector one site at a time, O(n*chi^3*d) and chi^2 memory.
    // `right`: the direction ic_dominant_fixed_point's own "right" case
    // needs (E_{n-1} applied first, mirroring idmrg.py's own
    // reversed(Es) + _apply_transfer); otherwise the left/forward one.
    static std::vector<Cplx>
    ic_apply_chain(std::vector<std::vector<Cplx>> const& cell,
                    std::vector<int> const& cd,
                    std::vector<int> const& chis, std::vector<Cplx> const& x,
                    bool right)
        {
        int n = (int)cell.size();
        std::vector<Cplx> out = x;
        if (right)
            for (int p=n-1;p>=0;--p)
                out = ic_apply_site_transfer(cell[p],chis[p],cd[p],chis[p+1],{},out);
        else
            for (int p=0;p<n;++p)
                out = ic_apply_site_transfer_from_left(cell[p],chis[p],cd[p],chis[p+1],out);
        return out;
        }

    // All eigenvalues and right eigenvectors of a general (non-Hermitian)
    // complex n x n row-major matrix, via itensor::zgeev_wrapper --
    // vx_dominant_eig's own decomposition step, factored out because the
    // small Hessenberg eigenproblem inside ic_arnoldi_dominant below needs
    // the FULL spectrum (evecs_col stays column-major, matching LAPACK's
    // own output directly).
    static void
    ic_geev_all(std::vector<Cplx> const& A_row, int n,
                 std::vector<Cplx>& evals, std::vector<Cplx>& evecs_col)
        {
        std::vector<Cplx> Acol((size_t)n*n);
        for (int i=0;i<n;++i)
        for (int j=0;j<n;++j)
            Acol[i+(size_t)j*n] = A_row[(size_t)i*n+j];
        evals.assign(n,Cplx(0,0));
        evecs_col.assign((size_t)n*n,Cplx(0,0));
        std::vector<Cplx> vl(1,Cplx(0,0));
        auto info = zgeev_wrapper('N','V',n,Acol.data(),evals.data(),
                                   vl.data(),evecs_col.data());
        if (info!=0)
            throw ITError("Chain::idmrg static correlators: zgeev_wrapper failed (info="+
                           std::to_string(info)+")");
        }

    // Transfer-matrix eigenproblems (chi^2 x chi^2) at or below this size
    // are solved densely; above it, iteratively (ic_arnoldi_dominant).
    // Same threshold, and the same reason for it, as pyitensor/idmrg.py's
    // own _DENSE_EIG_MAX: the dense route costs O(chi^6) TWICE over
    // (ic_full_transfer builds T at chi^6, then zgeev on it is another
    // chi^6), which at chi=24 already dominated an entire iDMRG solve --
    // measured directly, ~5s per vev()/correlator() call before this split
    // existed, against ~0.4s at chi=16.
    static constexpr int ic_dense_eig_max_ = 64;
    static constexpr int ic_arnoldi_krylov_ = 40;
    static constexpr int ic_arnoldi_restarts_ = 20;
    // Magnitude window within which two of Arnoldi's RITZ values count as
    // peripheral-tied. Much looser than vx_perron_tie_rtol_ on purpose:
    // that constant is applied to exact zgeev eigenvalues, these are
    // Krylov approximations, and a subdominant branch's Ritz magnitude is
    // routinely off by far more than 1e-6 while still being the same
    // peripheral eigenvalue physically.
    static constexpr double ic_arnoldi_tie_rtol_ = 1e-3;

    // The two largest-|lambda| eigenvalues, plus the dominant eigenvector,
    // of a linear map given only by its action on a flat length-n complex
    // vector -- a restarted Arnoldi, the matrix-free counterpart of
    // vx_dominant_eig (which forms and decomposes the whole matrix). The
    // runner-up eigenvalue is returned because the caller's
    // near-degeneracy guard needs it, exactly as pyitensor/idmrg.py asks
    // ARPACK for k=2 rather than k=1 for the same reason.
    //
    // The start vector is the identity, not a random one -- deterministic
    // (the dense route this replaces is, and every downstream
    // normalization diagnostic would otherwise vary run to run), and close
    // to the fixed point of an approximately-canonical cell anyway. Same
    // choice pyitensor makes for its own ARPACK v0.
    static void
    ic_arnoldi_dominant(std::function<std::vector<Cplx>(std::vector<Cplx> const&)> const& act,
                         int n, Cplx& eval0, Cplx& eval1, std::vector<Cplx>& vec0)
        {
        int m = std::min(ic_arnoldi_krylov_,n);
        if (m < 2) m = std::min(2,n);
        int chi = (int)std::lround(std::sqrt((double)n));
        std::vector<Cplx> v((size_t)n,Cplx(0,0));
        if (chi*chi == n) for (int i=0;i<chi;++i) v[(size_t)i*chi+i] = Cplx(1,0);
        else v.assign((size_t)n,Cplx(1,0));
        auto normalize = [](std::vector<Cplx>& x)
            {
            double s = 0.0;
            for (auto const& e : x) s += std::norm(e);
            s = std::sqrt(s);
            if (s > 0.0) for (auto & e : x) e /= s;
            return s;
            };
        normalize(v);
        eval0 = eval1 = Cplx(0,0);

        for (int rs=0; rs<=ic_arnoldi_restarts_; ++rs)
            {
            std::vector<std::vector<Cplx>> V;
            V.reserve(m);
            V.push_back(v);
            std::vector<Cplx> H((size_t)m*m,Cplx(0,0)); // row-major
            int mused = m;
            for (int j=0;j<m;++j)
                {
                auto w = act(V[j]);
                // Two Gram-Schmidt passes: one is not enough to keep the
                // Krylov basis orthogonal for a transfer matrix, whose
                // spectrum is strongly graded (the dominant eigenvalue sits
                // at ~1 and the rest decay), exactly the regime classical
                // Arnoldi loses orthogonality in.
                for (int pass=0;pass<2;++pass)
                for (int i=0;i<=j;++i)
                    {
                    Cplx c(0,0);
                    for (int k=0;k<n;++k) c += std::conj(V[i][k])*w[k];
                    H[(size_t)i*m+j] += c;
                    for (int k=0;k<n;++k) w[k] -= c*V[i][k];
                    }
                double beta = 0.0;
                for (auto const& e : w) beta += std::norm(e);
                beta = std::sqrt(beta);
                if (j+1 < m)
                    {
                    if (beta < 1e-13) { mused = j+1; break; } // invariant subspace
                    H[(size_t)(j+1)*m+j] = Cplx(beta,0);
                    for (auto & e : w) e /= beta;
                    V.push_back(std::move(w));
                    }
                }

            std::vector<Cplx> Hs((size_t)mused*mused);
            for (int i=0;i<mused;++i)
            for (int j=0;j<mused;++j)
                Hs[(size_t)i*mused+j] = H[(size_t)i*m+j];
            std::vector<Cplx> evals, evecs_col;
            ic_geev_all(Hs,mused,evals,evecs_col);
            std::vector<int> order(mused);
            for (int i=0;i<mused;++i) order[i]=i;
            std::sort(order.begin(),order.end(),
                       [&](int a,int b){ return std::abs(evals[a]) > std::abs(evals[b]); });
            // Perron selection happens HERE, not at the call site: only one
            // eigenvector is reconstructed and returned, so a caller handed
            // the magnitude-dominant Ritz pair has no way to recover the
            // +rho one if -rho edged ahead. See vx_perron_reorder.
            vx_perron_reorder(order,evals);
            // Among the peripheral (magnitude-tied) candidates, take the one
            // whose eigenvector actually is a FIXED POINT. Every caller of
            // this function wants a transfer-map fixed point and divides by
            // its trace, and that is exactly what separates the branches: a
            // period-2 state's -rho eigenvector carries opposite signs on
            // the two sublattices, so its trace cancels to ~0, while the
            // +rho (Perron) one is a positive matrix with an O(1) trace.
            //
            // Selecting on the eigenVALUE alone is not enough here. Ritz
            // values are approximate, so which of a +rho/-rho pair comes
            // out with the larger magnitude is partly numerical accident --
            // measured directly: on a half-filled/critical chain at D=16
            // this returned the -rho branch and the caller then died on
            // "dominant left fixed point has ~zero trace". The trace test
            // asks the question the caller actually cares about instead of
            // inferring it from an approximate eigenvalue.
            int chi_sq = (chi*chi == n) ? chi : 0;
            if (chi_sq > 0 && mused > 1)
                {
                double top = std::abs(evals[order[0]]);
                int ntied = 0;
                while (ntied < mused
                       && std::abs(evals[order[ntied]]) >= (1.0-ic_arnoldi_tie_rtol_)*top)
                    ++ntied;
                if (ntied > 1)
                    {
                    int pick = 0; double best = -1.0;
                    for (int c=0;c<ntied;++c)
                        {
                        std::vector<Cplx> xc((size_t)n,Cplx(0,0));
                        for (int i=0;i<mused;++i)
                            {
                            Cplx y = evecs_col[(size_t)i+(size_t)order[c]*mused];
                            for (int k=0;k<n;++k) xc[k] += y*V[i][k];
                            }
                        double nrm2 = 0.0;
                        for (auto const& e : xc) nrm2 += std::norm(e);
                        if (!(nrm2 > 0.0)) continue;
                        Cplx tr(0,0);
                        for (int i=0;i<chi_sq;++i) tr += xc[(size_t)i*chi_sq+i];
                        double score = std::abs(tr)/std::sqrt(nrm2);
                        if (score > best) { best = score; pick = c; }
                        }
                    if (pick != 0) std::swap(order[0],order[pick]);
                    }
                }
            eval0 = evals[order[0]];
            eval1 = mused>1 ? evals[order[1]] : Cplx(0,0);

            std::vector<Cplx> x((size_t)n,Cplx(0,0));
            for (int i=0;i<mused;++i)
                {
                Cplx y = evecs_col[(size_t)i+(size_t)order[0]*mused];
                for (int k=0;k<n;++k) x[k] += y*V[i][k];
                }
            if (normalize(x) == 0.0) break;
            v = std::move(x);

            auto Av = act(v);
            double res = 0.0;
            for (int k=0;k<n;++k) res += std::norm(Av[k]-eval0*v[k]);
            res = std::sqrt(res);
            if (res < 1e-11*std::max(1.0,std::abs(eval0))) break;
            }
        vec0 = std::move(v);
        }

    // (rho, eta): the dominant right (right=true) or left (right=false)
    // fixed point of the unit-cell transfer map, as a (chis[0],chis[0])
    // matrix normalized to trace 1 -- idmrg.py's own
    // _dominant_fixed_point, including its near-degeneracy guard (a single
    // dominant fixed point is not well defined when the leading eigenvalue
    // is (near-)degenerate; see _check_dominant_eigenvalue_nondegenerate's
    // own docstring for what that means physically). Dense below
    // ic_dense_eig_max_, matrix-free Arnoldi above it.
    static std::pair<std::vector<Cplx>,Cplx>
    ic_dominant_fixed_point(std::vector<std::vector<Cplx>> const& cell,
                             std::vector<int> const& cd,
                             std::vector<int> const& chis, bool right)
        {
        int chi = chis[0], n = chi*chi;
        if (n <= ic_dense_eig_max_)
            {
            auto T = ic_full_transfer(cell,cd,chis);
            return right ? vx_dominant_right_fixed_point(T,chi)
                          : vx_dominant_left_fixed_point(T,chi);
            }
        auto act = [&](std::vector<Cplx> const& x)
            { return ic_apply_chain(cell,cd,chis,x,right); };
        Cplx eta(0,0), eta1(0,0);
        std::vector<Cplx> vec;
        ic_arnoldi_dominant(act,n,eta,eta1,vec);
        vx_check_perron_nondegenerate(eta,eta1,"Chain::idmrg static correlators");
        Cplx tr = ic_trace(vec,chi);
        if (std::abs(tr) < 1e-13)
            throw ITError("Chain::idmrg static correlators: dominant fixed point has "
                           "~zero trace -- degenerate/ill-defined normalization");
        for (auto & e : vec) e /= tr;
        return {vec,eta};
        }

    // The same fixed point for a cell whose state names it approximately:
    // `guess` is the identity on the left, the squared Schmidt values on the
    // right. Where the leading eigenvalue is degenerate, or nearly so, the
    // products of the transfer with the guess keep the weights that the
    // state gives to its ordered branches, and an eigensolver returns any
    // combination of these or refuses. Port of idmrg.py's
    // _guided_fixed_point.
    static std::pair<std::vector<Cplx>,Cplx>
    ic_guided_fixed_point(std::vector<std::vector<Cplx>> const& cell,
                           std::vector<int> const& cd,
                           std::vector<int> const& chis, bool right,
                           std::vector<Cplx> const& guess)
        {
        int chi = chis[0], n = chi*chi;
        if ((int)guess.size() != n)
            return ic_dominant_fixed_point(cell,cd,chis,right);
        auto act = [&](std::vector<Cplx> const& x)
            { return ic_apply_chain(cell,cd,chis,x,right); };
        auto norm = [](std::vector<Cplx> const& x)
            { double a = 0.0; for (auto const& e : x) a += std::norm(e); return std::sqrt(a); };
        std::vector<Cplx> x = guess;
        Cplx tr = ic_trace(x,chi), eta(0,0);
        for (auto & e : x) e /= tr;
        double step = 1.0;
        auto products = [&](int count, double tol)
            {
            for (int k=0;k<count;++k)
                {
                auto y = act(x);
                eta = ic_trace(y,chi);
                for (auto & e : y) e /= eta;
                double d = 0.0;
                for (int i=0;i<n;++i) d += std::norm(y[i]-x[i]);
                step = std::sqrt(d)/norm(y);
                x = std::move(y);
                if (step <= tol) break;
                }
            };
        products(100,1e-14);
        if (step <= 1e-14) return {x,eta};
        std::pair<std::vector<Cplx>,Cplx> solved;
        try { solved = ic_dominant_fixed_point(cell,cd,chis,right); }
        catch (ITError const&)
            {
            products(5000,1e-9);
            if (step > 1e-9) throw;
            return {x,eta};
            }
        std::vector<Cplx> d((size_t)n);
        for (int i=0;i<n;++i) d[i] = solved.first[i]-x[i];
        double size = norm(d);
        if (size > 1e-8*norm(x))
            {
            auto r = act(d);
            for (int i=0;i<n;++i) r[i] -= solved.second*d[i];
            if (norm(r) < 1e-6*std::abs(solved.second)*size)
                {
                products(5000,1e-9);
                return {x,eta};
                }
            }
        return solved;
        }

    // The guesses (left, right) of a left-canonical cell with the Schmidt
    // values s on its outer bond; empty ones for an empty s.
    static std::vector<Cplx>
    ic_cell_guess(std::vector<double> const& s, bool right)
        {
        size_t D = s.size();
        std::vector<Cplx> g(D*D,Cplx(0,0));
        for (size_t i=0;i<D;++i) g[i*D+i] = right ? s[i]*s[i] : 1.0;
        return g;
        }

    // rho_after[p] = the fixed-point "everything strictly after cell
    // position p, wrapping back around" density matrix ((chis[p+1],
    // chis[p+1]), trace 1) -- idmrg.py's own _all_right_fixed_points.
    // `schmidt`: the Schmidt values of the outer bond, where they are known
    // (ic_guided_fixed_point).
    static std::pair<std::vector<std::vector<Cplx>>,Cplx>
    ic_all_right_fixed_points(std::vector<std::vector<Cplx>> const& cell,
                               std::vector<int> const& cd,
                               std::vector<int> const& chis,
                               std::vector<double> const& schmidt)
        {
        int n = (int)cell.size();
        auto [rho_full,eta] = ic_guided_fixed_point(cell,cd,chis,true,
                                                    ic_cell_guess(schmidt,true));
        std::vector<std::vector<Cplx>> rho_after(n);
        rho_after[n-1] = rho_full;
        auto cur = rho_full;
        for (int p=n-1;p>0;--p)
            {
            cur = ic_apply_site_transfer(cell[p],chis[p],cd[p],chis[p+1],{},cur);
            Cplx tr = ic_trace(cur,chis[p]);
            if (std::abs(tr) < 1e-13)
                throw ITError("Chain::idmrg static correlators: a right fixed-point "
                               "propagation step produced a ~zero-trace density matrix");
            for (auto & v : cur) v /= tr;
            rho_after[p-1] = cur;
            }
        return {rho_after,eta};
        }

    // rho_before[p] = the fixed point for "everything strictly before cell
    // position p, wrapping back around" ((chis[p],chis[p])), plus the
    // accumulated per-step trace factors divided out along the way
    // (`scales`, needed only by ic_canonicalize_cell -- see idmrg.py's own
    // _all_left_fixed_points for why G_left, unlike G_right, is not
    // invariant to that renormalization).
    static std::tuple<std::vector<std::vector<Cplx>>,Cplx,std::vector<double>>
    ic_all_left_fixed_points(std::vector<std::vector<Cplx>> const& cell,
                              std::vector<int> const& cd,
                              std::vector<int> const& chis,
                              std::vector<double> const& schmidt)
        {
        int n = (int)cell.size();
        auto [rho_full,eta] = ic_guided_fixed_point(cell,cd,chis,false,
                                                    ic_cell_guess(schmidt,false));
        std::vector<std::vector<Cplx>> rho_before(n);
        std::vector<double> scales(n,1.0);
        rho_before[0] = rho_full;
        auto cur = rho_full;
        double scale = 1.0;
        for (int p=0;p<n-1;++p)
            {
            cur = ic_apply_site_transfer_from_left(cell[p],chis[p],cd[p],chis[p+1],cur);
            Cplx tr = ic_trace(cur,chis[p+1]);
            if (std::abs(tr) < 1e-13)
                throw ITError("Chain::idmrg static correlators: a left fixed-point "
                               "propagation step produced a ~zero-trace density matrix");
            for (auto & v : cur) v /= tr;
            scale *= tr.real();
            scales[p+1] = scale;
            rho_before[p+1] = cur;
            }
        return {rho_before,eta,scales};
        }

    // <...> for an operator string already composed into `running`, closed
    // against the left fixed point *at the string's own starting position*
    // rather than an implicit identity, and divided by the same
    // contraction with the operators dropped (`running_id`) -- direct port
    // of idmrg.py's own _expectation, including both of the details that
    // function's docstring flags as load-bearing (which left fixed point,
    // and that the denominator is the same contraction rather than a bare
    // trace).
    static Cplx
    ic_expectation(std::vector<std::vector<Cplx>> const& l_before,
                    int n_cell,
                    std::vector<Cplx> const& running,
                    std::vector<Cplx> const& running_id,
                    int nl, int nr,
                    std::vector<Cplx> const& rho_after_j, int k_start)
        {
        auto const& l = l_before[k_start % n_cell];
        auto num_v = ic_matvec(running,nl,nr,rho_after_j);
        auto den_v = ic_matvec(running_id,nl,nr,rho_after_j);
        Cplx num(0,0), den(0,0);
        for (int i=0;i<nl;++i) { num += l[i]*num_v[i]; den += l[i]*den_v[i]; }
        if (std::abs(den) < 1e-300)
            throw ITError("Chain::idmrg static correlators: zero normalization");
        return num/den;
        }

    // ic_expectation's own final closure, given the left fixed point at the
    // string's starting position and the two already-propagated boundary
    // matrices -- split out so callers that propagate site by site
    // (ic_apply_site_transfer) never build a composed transfer matrix just
    // to apply it once. Mirrors pyitensor/idmrg.py's _close_expectation.
    static Cplx
    ic_close_expectation(std::vector<Cplx> const& l, int nl,
                          std::vector<Cplx> const& x_num,
                          std::vector<Cplx> const& x_den)
        {
        Cplx num(0,0), den(0,0);
        for (int i=0;i<nl;++i) { num += l[i]*x_num[i]; den += l[i]*x_den[i]; }
        if (std::abs(den) < 1e-300)
            throw ITError("Chain::idmrg static correlators: zero normalization");
        return num/den;
        }

    // Build (once) both families of fixed points of the converged cell,
    // and cache them on this Chain until the next idmrg_ground_state() run
    // invalidates them.
    //
    // pyitensor/idmrg.py recomputes all of this inside every single
    // onsite_expectation/two_point_correlator call (and _expectation
    // recomputes the left family a second time within the same call). That
    // is pure repetition -- none of it depends on which operator is being
    // measured, and the converged cell never changes between measurements
    // -- and it is not cheap: these are the transfer-matrix eigenproblems,
    // by far the dominant cost of a measurement. Caching is why a full
    // correlator sweep on this backend costs about one measurement's worth
    // of eigensolve rather than one per r.
    void
    ic_build_cache() const
        {
        if (ic_cache_valid_) return;
        int n = (int)idmrg_cell_.size();
        ic_chis_.assign(n+1,0);
        for (int k=0;k<n;++k) ic_chis_[k] = idmrg_cell_l_[k];
        ic_chis_[n] = idmrg_cell_l_[0];
        auto rr = ic_all_right_fixed_points(idmrg_cell_,idmrg_cell_d_,ic_chis_,idmrg_cell_s_);
        ic_rho_after_ = std::move(rr.first);
        auto ll = ic_all_left_fixed_points(idmrg_cell_,idmrg_cell_d_,ic_chis_,idmrg_cell_s_);
        ic_l_before_ = std::move(std::get<0>(ll));
        ic_cache_valid_ = true;
        }

    // The window's own counterpart of ic_build_cache, on the RAW (un-re-
    // gauged) cell instead of the canonical one -- see idmrg_cell_raw_'s
    // own declaration for why the window cannot use the canonical cell,
    // and pyitensor/idmrg_window.py's _close_array_chain for the
    // Python-side original. Same contents (both families of fixed
    // points), same invalidation, and the same reason
    // for caching: none of it depends on which operator is measured, on
    // x, or on the time step, so recomputing the transfer-matrix
    // eigenproblems inside every one of a run's nt*len(x_values)
    // snapshots would be pure repetition.
    void
    iw_build_cache() const
        {
        if (iw_cache_valid_) return;
        iw_require_cell("iw_build_cache");
        int n = (int)idmrg_cell_raw_.size();
        // chis[n] = chis[0]: the cell wraps. That is only meaningful if
        // the last position's own right bond really has the first
        // position's own left dimension -- i.e. dim(HR_ket)==dim(HL_ket)
        // for the raw cell, whose two outer legs are exactly those. A
        // mismatch means the growing algorithm has not settled into a
        // translationally-invariant state yet.
        if (idmrg_cell_raw_r_[n-1] != idmrg_cell_raw_l_[0])
            throw std::runtime_error(
                  "Chain::td_dynamical_correlator_window: the converged unit "
                  "cell's own wraparound bond dimension is inconsistent (its "
                  "right edge is " + std::to_string(idmrg_cell_raw_r_[n-1]) +
                  ", its left edge " + std::to_string(idmrg_cell_raw_l_[0]) +
                  ") -- a tiled window needs these to agree; try a different "
                  "maxm/maxiter/etol combination for gs_energy()/"
                  "idmrg_ground_state()");
        iw_chis_.assign(n+1,0);
        for (int k=0;k<n;++k) iw_chis_[k] = idmrg_cell_raw_l_[k];
        iw_chis_[n] = idmrg_cell_raw_l_[0];
        auto rr = ic_all_right_fixed_points(idmrg_cell_raw_,idmrg_cell_raw_d_,iw_chis_,idmrg_cell_raw_s_);
        iw_rho_after_ = std::move(rr.first);
        auto ll = ic_all_left_fixed_points(idmrg_cell_raw_,idmrg_cell_raw_d_,iw_chis_,idmrg_cell_raw_s_);
        iw_l_before_ = std::move(std::get<0>(ll));
        // The Schmidt matrix of the bond at the right edge of a window:
        // the Hermitian square root of the right fixed point after the
        // cell, row-major [ket,bra] like the fixed point itself, so that
        // Y Y = rho exactly. pyitensor/idmrg_window.py's _right_bond_matrix.
        {
        int D = iw_chis_[n];
        std::vector<double> evals; std::vector<Cplx> evecs_col;
        vx_hermitian_eig_full(vx_hermitize(iw_rho_after_[n-1],D),D,evals,evecs_col);
        iw_Y_.assign((size_t)D*D,Cplx(0,0));
        for (int k=0;k<D;++k)
            {
            if (!(evals[k] > 0.0)) continue;
            double y = std::sqrt(evals[k]);
            for (int i=0;i<D;++i)
            for (int j=0;j<D;++j)
                iw_Y_[(size_t)i*D+j] += y*evecs_col[i+(size_t)k*D]
                                         *std::conj(evecs_col[j+(size_t)k*D]);
            }
        }
        iw_cache_valid_ = true;
        }

    void
    iw_require_cell(const char* who) const
        {
        if (!have_idmrg_cell_raw_)
            throw std::runtime_error(std::string("Chain::")+who+": called before "
                           "idmrg_ground_state, or the growing algorithm never "
                           "produced a gauge-consistent unit cell (maxiter must be "
                           "large enough for at least two macro-iterations)");
        }

    void
    ic_require_cell(const char* who) const
        {
        if (!have_idmrg_cell_)
            throw ITError(std::string("Chain::")+who+": called before "
                           "idmrg_ground_state, or the growing algorithm never "
                           "produced a gauge-consistent unit cell (maxiter must be "
                           "large enough for at least two macro-iterations)");
        }

    // The gauge-consistent unit cell re-gauged into left-canonical form and
    // normalized to a per-cell transfer eigenvalue of exactly 1 -- C++ port
    // of pyitensor/idmrg.py's _canonical_theta_cell + the two-position case
    // of _canonicalize_periodic (vx_canonicalize_n1 above is the same
    // construction specialized to VUMPS's single grouped supersite; this
    // one has to stay rectangular, see this section's own top comment).
    // A_1 is already an exact isometry (it is svd()'s own U), but
    // A_2 = S.V.lambda_o^-1 is only approximately one, which shows up as a
    // transfer eigenvalue of 1.00001 rather than 1 if left alone.
    // Returns false (leaving the cell raw) when the transfer spectrum is
    // (near-)degenerate -- expectation values still come out right via
    // ic_expectation, which normalizes by its own denominator; only the
    // norm diagnostic is then slightly off. Same fallback pyitensor takes.
    bool
    ic_canonicalize_cell(std::vector<std::vector<Cplx>>& cell,
                          std::vector<int>& cl, std::vector<int> const& cd,
                          std::vector<int>& cr,
                          std::vector<double>& schmidt) const
        {
        int n = (int)cell.size();
        std::vector<int> chis(n+1);
        for (int k=0;k<n;++k) chis[k] = cl[k];
        chis[n] = cl[0];

        std::vector<std::vector<Cplx>> rho_after, rho_L;
        Cplx eta_R(0,0), eta_L(0,0);
        std::vector<double> scales;
        try
            {
            auto rr = ic_all_right_fixed_points(cell,cd,chis,schmidt);
            rho_after = rr.first; eta_R = rr.second;
            auto ll = ic_all_left_fixed_points(cell,cd,chis,schmidt);
            rho_L = std::get<0>(ll); eta_L = std::get<1>(ll); scales = std::get<2>(ll);
            }
        catch (ITError const&)
            {
            return false; // degenerate transfer spectrum -- leave the cell raw
            }
        if (std::abs(eta_L-eta_R) > 1e-6*std::max(1.0,std::abs(eta_R)))
            return false;

        // rho_R_before[p] = "everything after position p-1" = rho_after[p-1].
        std::vector<std::vector<Cplx>> rho_R_before(n);
        for (int p=0;p<n;++p) rho_R_before[p] = rho_after[(p-1+n)%n];
        // Undo ic_all_left_fixed_points' own per-cut renormalization, and
        // transpose into the (bra,ket) convention the isometry identity
        // below needs -- see idmrg.py's own _canonicalize_periodic for the
        // full derivation of both steps (each was a separately-diagnosed
        // bug there).
        for (int p=0;p<n;++p)
            {
            int D = chis[p];
            std::vector<Cplx> t((size_t)D*D);
            for (int i=0;i<D;++i)
            for (int j=0;j<D;++j)
                t[(size_t)j*D+i] = rho_L[p][(size_t)i*D+j]*scales[p];
            rho_L[p] = std::move(t);
            }

        std::vector<std::vector<Cplx>> G_left(n), G_right(n);
        std::vector<int> keep_n(n,0);
        std::vector<double> new_schmidt;
        for (int p=0;p<n;++p)
            {
            int D = chis[p];
            int kx=0, ky=0;
            auto X = vx_psd_sqrt_factor(rho_L[p],D,kx);        // (kx,D)
            auto Ydag = vx_psd_sqrt_factor(rho_R_before[p],D,ky); // (ky,D) == Y^H
            auto Y = vx_dagger(Ydag,ky,D);                     // (D,ky)
            auto M = vx_matmul(X,kx,D,Y,D,ky);                 // (kx,ky)
            std::vector<Cplx> Usvd, Vt; std::vector<double> s;
            vx_economy_svd_full(M,kx,ky,Usvd,s,Vt);
            int rk = (int)s.size();
            int keep = vx_truncate(s,0.0,0,1);
            keep_n[p] = keep;
            if (p==0) new_schmidt.assign(s.begin(),s.begin()+keep);
            std::vector<Cplx> Uk((size_t)kx*keep), Vtk((size_t)keep*ky);
            for (int i=0;i<kx;++i) for (int j=0;j<keep;++j) Uk[(size_t)i*keep+j] = Usvd[(size_t)i*rk+j];
            for (int i=0;i<keep;++i) for (int j=0;j<ky;++j) Vtk[(size_t)i*ky+j] = Vt[(size_t)i*ky+j];
            auto Udag = vx_dagger(Uk,kx,keep);                 // (keep,kx)
            G_left[p] = vx_matmul(Udag,keep,kx,X,kx,D);        // (keep,D)
            auto Vtkdag = vx_dagger(Vtk,keep,ky);              // (ky,keep)
            auto YV = vx_matmul(Y,D,ky,Vtkdag,ky,keep);        // (D,keep)
            G_right[p].assign((size_t)D*keep,Cplx(0,0));
            for (int i=0;i<D;++i)
            for (int j=0;j<keep;++j)
                G_right[p][(size_t)i*keep+j] = YV[(size_t)i*keep+j]/s[j];
            }

        std::vector<std::vector<Cplx>> new_cell(n);
        for (int p=0;p<n;++p)
            {
            int a_n = keep_n[p], d = cd[p], b_n = chis[p], c_n = chis[p+1];
            int e_n = keep_n[(p+1)%n];
            std::vector<Cplx> arr((size_t)a_n*d*e_n,Cplx(0,0));
            for (int a=0;a<a_n;++a)
            for (int q=0;q<d;++q)
            for (int e=0;e<e_n;++e)
                {
                Cplx acc(0,0);
                for (int b=0;b<b_n;++b)
                    {
                    Cplx inner(0,0);
                    for (int c=0;c<c_n;++c)
                        inner += cell[p][((size_t)b*d+q)*c_n+c]*G_right[(p+1)%n][(size_t)c*e_n+e];
                    acc += G_left[p][(size_t)a*b_n+b]*inner;
                    }
                arr[((size_t)a*d+q)*e_n+e] = acc;
                }
            new_cell[p] = std::move(arr);
            }

        // Left-canonicality check, at the same 1e-4 tolerance (and for the
        // same conditioning reason) idmrg.py's own _canonicalize_periodic
        // uses. Failing it abandons the re-gauging and keeps the raw cell,
        // rather than failing the whole ground-state run -- exactly what
        // pyitensor does, since _canonical_theta_cell wraps its
        // _canonicalize_periodic call in `except RuntimeError: return
        // cell` and that function raises RuntimeError for this very check.
        // Not hypothetical: the critical (gapless) Heisenberg chain at
        // maxm=30 lands at ~4e-4 here, because the growing algorithm's own
        // outer environment bond is still visibly short of a true Schmidt
        // basis of the converged state at that point. Expectation values
        // survive it -- ic_expectation closes against the left fixed point
        // and divides by the same contraction with the operators dropped,
        // so a non-canonical cell is normalized away rather than
        // mis-measured (that is precisely why _expectation stopped assuming
        // an identity left fixed point, see its own docstring); only the
        // eta-based norm diagnostic would be off, and nothing here consumes
        // one.
        for (int p=0;p<n;++p)
            {
            int a_n = keep_n[p], d = cd[p], e_n = keep_n[(p+1)%n];
            double worst = 0.0;
            for (int c=0;c<e_n;++c)
            for (int e=0;e<e_n;++e)
                {
                Cplx acc(0,0);
                for (int a=0;a<a_n;++a)
                for (int q=0;q<d;++q)
                    acc += std::conj(new_cell[p][((size_t)a*d+q)*e_n+c])
                            *new_cell[p][((size_t)a*d+q)*e_n+e];
                if (c==e) acc -= Cplx(1,0);
                worst = std::max(worst,std::abs(acc));
                }
            if (worst > 1e-4)
                {
                if (verbose_)
                    println("idmrg: unit-cell canonicalization left a ",worst,
                            " deviation from left-canonical form -- keeping the raw cell");
                return false;
                }
            }

        // ...and normalize to a per-cell transfer eigenvalue of exactly 1
        // (re-gauging alone does not get there -- see idmrg.py's own
        // _canonical_theta_cell). A pure normalization: ic_expectation
        // divides by the same fixed-point contraction, so it cannot change
        // an expectation value.
        double eta = eta_R.real();
        double scale = std::abs(eta) > 0.0 ? std::pow(eta,-1.0/(2.0*n)) : 1.0;
        for (int p=0;p<n;++p)
            for (auto & v : new_cell[p]) v *= scale;

        cell = std::move(new_cell);
        schmidt = std::move(new_schmidt);
        for (int p=0;p<n;++p) { cl[p] = keep_n[p]; cr[p] = keep_n[(p+1)%n]; }
        return true;
        }

    // A 1-based window site index near the geometric middle whose own
    // sublattice position ((site-1)%n_uc) equals p_i -- C++ analogue of
    // idmrg_window.py's own _default_center.
    static int
    idmrg_window_center(int n_window, int n_uc, int p_i)
        {
        int n = n_window*n_uc;
        int mid = n/2+1;
        for (int offset=0; offset<n_uc; ++offset)
            {
            int site = mid+offset;
            if (1<=site && site<=n && (site-1)%n_uc==p_i) return site;
            }
        throw ITError("Chain::td_dynamical_correlator_window: idmrg_window_center "
              "found no matching site -- this should be unreachable");
        return -1;
        }

    struct IdmrgWindow
        {
        MPS psi;
        MPO mpo;
        int n = 0;
        // Realized window size in UNIT CELLS. Generally >= the n_window
        // the caller asked for: the tiling unit is the 2-site cell
        // (idmrg_cell_raw_), which is n_cell/n_uc unit cells long -- 1 for
        // n_uc=2 (nothing changes), 2 for n_uc=1, where an odd n_window is
        // rounded up so the realized window is never smaller than asked.
        // Every downstream site/sublattice computation (idmrg_window_center
        // above all) must use this, not the requested value.
        int n_window_uc = 0;
        std::vector<Index> phys; // phys[i-1] = window position i's own physical Index
        };

    // Dense (chi_l,d,chi_r) row-major array back into an ITensor over the
    // given (left,phys,right) Index triple -- inverse of
    // idmrg_tensor_to_lpr_array, used to lift the raw unit cell (kept as
    // plain arrays, see idmrg_cell_raw_) into the ITensor objects a real
    // MPS needs.
    static ITensor
    idmrg_lpr_array_to_tensor(std::vector<Cplx> const& A, Index const& left,
                               Index const& phys, Index const& right)
        {
        int chi_l = dim(left), d = dim(phys), chi_r = dim(right);
        if ((size_t)chi_l*d*chi_r != A.size())
            throw std::runtime_error("Chain::idmrg_lpr_array_to_tensor: shape mismatch");
        ITensor T(left,phys,right);
        for (int l=1;l<=chi_l;++l)
        for (int sI=1;sI<=d;++sI)
        for (int r=1;r<=chi_r;++r)
            T.set(left(l),phys(sI),right(r),
                   A[((size_t)(l-1)*d+(sI-1))*chi_r+(r-1)]);
        return T;
        }

    // Finite MPS/MPO covering `n_window` unit cells (rounded up to a whole
    // number of 2-site cells, see IdmrgWindow::n_window_uc), built by
    // tiling the gauge-consistent RAW unit cell idmrg_cell_raw_ and
    // idmrg_rows_ and capping the two open ends with idmrg_HL_ket_/
    // idmrg_HR_ket_ (ket) and idmrg_HL_mpo_/idmrg_HR_mpo_ (mpo) -- C++
    // analogue of idmrg_window.py's own build_window/_tile_periodic.
    //
    // Tiles idmrg_cell_raw_, NOT the raw per-micro-step idmrg_U_ factors
    // this used to tile. idmrg_U_'s two ends live in bond bases minted by
    // *different* micro-steps, so every copy boundary in a multi-copy
    // window silently identifies two different bases: the window's energy
    // stays right while its static observables do not. That is exactly the
    // failure idmrg_theta_cell exists to remove, and it was measured here
    // as an S(x,t=0) missing the exact static two_point_correlator by up
    // to 1.7e-1 on a plain Heisenberg chain (no fermions, no strings, any
    // operator; x=0 exact, error growing with |x|). See idmrg_cell_raw_'s
    // own declaration for why the RAW cell rather than the canonicalized
    // idmrg_cell_ static observables use: only the raw cell's outer legs
    // are still literally idmrg_HL_ket_/idmrg_HR_ket_, i.e. only it
    // attaches to the environment caps below with no assumption at all.
    //
    // Every window position gets its own genuinely fresh physical Index
    // (via idmrg_rows_[p].d, not sites_.si(p+1)) -- unlike pyitensor's own
    // _tile_periodic (which reuses sites_uc's own physical Index across
    // every copy of a given sublattice position, needing a separate
    // _refresh_physical_legs fix for n_uc==1, see that module's own
    // docstring), this sidesteps that whole bug class structurally: no two
    // window positions can ever collide on a shared physical Index,
    // regardless of n_uc.
    //
    // MPS::position()'s own initial canonicalization (called automatically
    // by TDVPWorker, see TDVP/tdvp.h, whenever `!isOrtho(psi) ||
    // psi.leftLim()!=0`) is relied on to establish a genuine canonical
    // form on first use, rather than this method asserting one itself --
    // psi.leftLim(0)/rightLim(n+1) below deliberately declares "nothing
    // orthogonal yet" (rightLim()-leftLim() != 1, so isOrtho() is false)
    // so that automatic canonicalization is guaranteed to trigger.
    IdmrgWindow
    idmrg_build_window(int n_window) const
        {
        iw_require_cell("idmrg_build_window");
        iw_build_cache(); // also runs the wraparound-dimension check
        int n_uc = idmrg_n_uc_;
        int n_cell = (int)idmrg_cell_raw_.size();
        // n_window counts unit cells but the tiling unit is the cell.
        // Round the copy count up so the realized window is never smaller
        // than the caller asked for, and record the realized size in unit
        // cells so every downstream site/sublattice computation stays
        // exact (mirrors build_window's own uc_per_cell/n_copies).
        int uc_per_cell = n_cell/n_uc;
        int n_copies = (n_window + uc_per_cell - 1)/uc_per_cell;
        int n = n_copies*n_cell;

        static const TagSet link_tag("Link"), site_tag("Site");
        IdmrgWindow win;
        win.n = n;
        win.n_window_uc = n_copies*uc_per_cell;
        win.phys.resize(n);
        std::vector<ITensor> ket(n), mpoT(n);

        Index ket_left = idmrg_HL_ket_;
        Index mpo_left = idmrg_HL_mpo_;
        if (dim(ket_left) != idmrg_cell_raw_l_[0])
            throw std::runtime_error(
                  "Chain::idmrg_build_window: the converged cell's own left "
                  "bond dimension does not match the stored environment "
                  "snapshot's -- should be unreachable, since the cell is "
                  "seeded at the very micro-step that snapshot is taken at");
        for (int c=0; c<n_copies; ++c)
            {
            bool last_copy = (c==n_copies-1);
            for (int k=0; k<n_cell; ++k)
                {
                int i = c*n_cell+k+1; // 1-based window position
                int p = k%n_uc;       // sublattice at this cell position
                bool at_end = last_copy && (k==n_cell-1);

                win.phys[i-1] = Index(idmrg_rows_[p].d,site_tag);
                Index ket_right = at_end ? idmrg_HR_ket_
                                          : Index(idmrg_cell_raw_r_[k],link_tag);
                if (at_end)
                    {
                    // The last tensor carries the Schmidt matrix of the
                    // right bond, AY[l,s,q] = sum_r A[l,s,r] Y[r,q]: the
                    // tiled cell is left-canonical and ends in lambda_o^-1,
                    // and the window is the state in the orthonormal basis
                    // of the right block, the one idmrg_HR_ is written in.
                    // Without it the window is not an eigenstate of the
                    // capped Hamiltonian (build_window of idmrg_window.py).
                    int cl = idmrg_cell_raw_l_[k], cd = idmrg_cell_raw_d_[k];
                    int cr = idmrg_cell_raw_r_[k];
                    auto const& A = idmrg_cell_raw_[k];
                    std::vector<Cplx> AY((size_t)cl*cd*cr,Cplx(0,0));
                    for (int lI=0;lI<cl;++lI)
                    for (int sI=0;sI<cd;++sI)
                    for (int rI=0;rI<cr;++rI)
                        {
                        Cplx a = A[((size_t)lI*cd+sI)*cr+rI];
                        for (int qI=0;qI<cr;++qI)
                            AY[((size_t)lI*cd+sI)*cr+qI] += a*iw_Y_[(size_t)rI*cr+qI];
                        }
                    ket[i-1] = idmrg_lpr_array_to_tensor(AY,ket_left,
                                                          win.phys[i-1],ket_right);
                    }
                else
                    ket[i-1] = idmrg_lpr_array_to_tensor(idmrg_cell_raw_[k],ket_left,
                                                          win.phys[i-1],ket_right);

                Index mpo_right = at_end ? idmrg_HR_mpo_ : Index(idmrg_rows_[p].right_n,link_tag);
                mpoT[i-1] = idmrg_make_W(idmrg_rows_[p], mpo_left, mpo_right,
                                          win.phys[i-1], prime(win.phys[i-1]));

                ket_left = ket_right;
                mpo_left = mpo_right;
                }
            }

        MPS psi(n);
        MPO H(n);
        for (int i=1;i<=n;++i) { psi.set(i,ket[i-1]); H.set(i,mpoT[i-1]); }
        psi.leftLim(0); psi.rightLim(n+1);
        win.psi = psi;
        win.mpo = H;
        return win;
        }

    // Apply named single-site operator `opname` to window position `site`
    // (1-based), in place -- Sec. V.1 step 3 of arXiv:1804.09163
    // (A^dagger_0|psi>/B_0|psi>), C++ analogue of idmrg_window.py's own
    // apply_local_operator.
    //
    // Fermionic (parity-odd) `opname`: a bare C/Cdag matrix is not the
    // physical fermionic operator -- under Jordan-Wigner the operator at
    // site s is (prod_{j<s} F_j) O_s, so the string is applied explicitly
    // on every window site left of `site`. The rest of the string, the
    // parity P_L of the frozen left block, goes into the evolution: the
    // caller evolves this window with idmrg_window_parity_env(LH), see
    // there and idmrg_window.py's own apply_local_operator.
    void
    idmrg_window_apply_local_op(IdmrgWindow& win, int site, std::string const& opname) const
        {
        int n_uc = idmrg_n_uc_;
        if (idmrg_is_fermionic(opname))
            for (int j=1;j<site;++j)
                {
                int pj = (j-1)%n_uc;
                ITensor FT = idmrg_op_itensor(win.phys[j-1],pj,"F");
                ITensor Tj = win.psi.A(j)*FT;
                Tj.noPrime("Site");
                win.psi.set(j,Tj);
                }
        int p = (site-1)%n_uc;
        Index phys = win.phys[site-1];
        ITensor OpT = idmrg_op_itensor(phys,p,opname);
        ITensor newT = win.psi.A(site)*OpT;
        newT.noPrime("Site");
        win.psi.set(site,newT);
        }

    // One sign per channel of the MPO bond at the left edge of the cell
    // (idmrg_HL_mpo_): +1 when the operator the channel has applied to its
    // left is parity-even, -1 when it is parity-odd. Read off the automaton
    // rows: "S" and "F" carry even operators, and a transition multiplies
    // the sign of the channel it leaves by the parity of its block, the
    // sign of F M F against M. A block of no definite parity, or two paths
    // that disagree, mean a Hamiltonian that does not conserve the fermion
    // parity. C++ port of idmrg_window.py's own _mpo_bond_parities.
    std::vector<int>
    idmrg_window_bond_parities() const
        {
        int n_uc = idmrg_n_uc_;
        std::vector<std::vector<int>> sg(n_uc);
        std::vector<std::vector<Cplx>> Fs(n_uc);
        for (int p=0;p<n_uc;++p)
            {
            sg[p].assign(idmrg_rows_[p].left_n,0);
            sg[p][0] = 1; // S
            sg[p][1] = 1; // F
            Fs[p] = idmrg_op_dense(p,"F");
            }
        bool changed = true;
        while (changed)
            {
            changed = false;
            for (int p=0;p<n_uc;++p)
                {
                auto const& row = idmrg_rows_[p];
                int q = (p+1)%n_uc, d = row.d;
                for (int li=0;li<row.left_n;++li)
                    {
                    if (sg[p][li]==0) continue;
                    for (int ri=0;ri<row.right_n;++ri)
                        {
                        size_t base = ((size_t)li*row.right_n+ri)*d*d;
                        std::vector<Cplx> M(row.flat.begin()+base,
                                            row.flat.begin()+base+(size_t)d*d);
                        auto FMF = idmrg_matmul(Fs[p],idmrg_matmul(M,Fs[p],d),d);
                        double nrm = 0.0, even = 0.0, odd = 0.0;
                        for (int k=0;k<d*d;++k)
                            {
                            nrm += std::norm(M[k]);
                            even += std::norm(FMF[k]-M[k]);
                            odd += std::norm(FMF[k]+M[k]);
                            }
                        if (nrm == 0.0) continue;
                        int s = 0;
                        if (even <= 1e-20*nrm) s = sg[p][li];
                        else if (odd <= 1e-20*nrm) s = -sg[p][li];
                        if (s==0 || (sg[q][ri]!=0 && sg[q][ri]!=s))
                            throw std::invalid_argument(
                                  "Chain::td_dynamical_correlator_window: the "
                                  "Hamiltonian does not conserve the fermion "
                                  "parity, so the Jordan-Wigner string of a "
                                  "fermionic operator cannot be carried through "
                                  "the time evolution");
                        if (sg[q][ri]==0) { sg[q][ri] = s; changed = true; }
                        }
                    }
                }
            }
        for (auto & s : sg[0]) if (s==0) s = 1; // a channel nothing reaches
        return sg[0];
        }

    // LH conjugated by the fermion parity of the frozen left block,
    // P_L H_L P_L: the operator of every parity-odd channel of its MPO leg
    // changes sign. A window perturbed by a fermionic operator evolves
    // with it, since P_L exp(-iHt) P_L = exp(-i P_L H P_L t) and P_L is the
    // part of the Jordan-Wigner string left of the window. Exact for any
    // state. With the plain LH every fermionic S(x,t) had an error linear
    // in t that no window size removes.
    ITensor
    idmrg_window_parity_env(ITensor const& LH) const
        {
        auto sg = idmrg_window_bond_parities();
        Index m = idmrg_HL_mpo_;
        if ((int)sg.size() != dim(m))
            throw std::runtime_error("Chain::td_dynamical_correlator_window: the MPO "
                  "leg of the left environment does not have the channels of "
                  "the automaton");
        Index m2 = sim(m);
        ITensor D(m,m2);
        for (int k=1;k<=dim(m);++k) D.set(m(k),m2(k),Cplx(double(sg[k-1]),0.0));
        ITensor flipped = LH*D;
        return replaceInds(flipped,{m2},{m});
        }

    // Dense (chi_l,d,chi_r) array (row-major) for ITensor T, given its own
    // (left,phys,right) Index triple -- C++ analogue of idmrg.py's own
    // _to_array_lpr, used only by idmrg_window_snapshot_correlator below
    // (see that method's own comment for why plain dense arrays, not
    // ITensor objects with their own Index bookkeeping, are the right tool
    // for this specific sub-computation).
    static std::vector<Cplx>
    idmrg_tensor_to_lpr_array(ITensor const& T, Index const& left, Index const& phys, Index const& right)
        {
        int chi_l = dim(left), d = dim(phys), chi_r = dim(right);
        std::vector<Cplx> out((size_t)chi_l*d*chi_r,Cplx(0,0));
        for (int l=1;l<=chi_l;++l)
        for (int s=1;s<=d;++s)
        for (int r=1;r<=chi_r;++r)
            out[((size_t)(l-1)*d+(s-1))*chi_r+(r-1)] = eltC(T,left(l),phys(s),right(r));
        return out;
        }

    // Sum over a chain of doubled (ket,conj(bra)) transfer steps, closed
    // on the left by the tiled cell's own left transfer fixed point
    // (l_left, iw_build_cache's own iw_l_before_[0]) and on the right by
    // its right one (rho_right, iw_rho_after_[n_cell-1]) -- C++ analogue
    // of idmrg_window.py's own _close_array_chain, whose own comment
    // records why a bare trace on the left is not good enough here. The
    // caller divides by the same contraction over the unperturbed ground
    // state, see idmrg_window_snapshot_correlator.
    // bra_arrays/ket_arrays: same-length lists of flat
    // (chi_l,d,chi_r) arrays (idmrg_tensor_to_lpr_array's own layout),
    // aligned site by site; deliberately plain dense arrays rather than
    // ITensor objects, exactly as idmrg_window.py's own docstring explains
    // for the identical Python-side computation: ket_arrays come from the
    // window's own (generally non-uniform, TDVP-evolved) tensors, whose
    // *internal* bond Index identities are freely re-minted by every SVD
    // step and share no Index bookkeeping with bra_arrays' own fresh,
    // independently-built (static, periodic idmrg_U_-tiled) tensors at
    // all. Unlike an earlier version of this function, ket's own
    // (l,d,r) shape at each site is *not* assumed equal to bra's own --
    // ket's bond dimension generally *grows* under TDVP (up to maxdim) as
    // entanglement spreads from the perturbation, while bra's stays fixed
    // at the original converged unit cell's own (generally smaller)
    // natural bond dimension; only the shared physical dimension `d` is
    // required to match at each site (guaranteed by construction: both
    // sides are built over the same per-sublattice physical type).
    // Confirmed the hard way: an earlier version that assumed a shared
    // (l,r) indexed bra_arrays out of bounds using ket's own (generally
    // larger) dimension, segfaulting a few TDVP steps in once ket's bond
    // dimension had grown past bra's.
    //
    // The final right-edge contraction (`out=sum_{r,R} left_traced[r,R]*
    // rho_right[r,R]`) still requires ket's own accumulated right
    // dimension (Er) to equal rho_right's own dimension (chi_right, the
    // converged cell's own wraparound bond dimension) -- a genuine
    // requirement of the method itself (idmrg_window.py's own
    // `_close_array_chain` has the identical constraint, via its final
    // `np.einsum('rR,rR->', left_traced, rho_after[p_right])`, which would
    // likewise raise a shape-mismatch error if this failed to hold), not
    // an artifact of this port: it holds once the window's own true
    // right-edge bond dimension (idmrg_HR_ket_, the accumulated growth
    // environment) has saturated to the *same* value as the cell's own
    // wraparound bond -- typically true once maxm/niter
    // are large enough for both to hit the same maxm ceiling. If it
    // doesn't hold, this raises a clear Error() (see the check below)
    // rather than segfaulting or silently truncating.
    static Cplx
    idmrg_close_array_chain(std::vector<std::vector<Cplx>> const& bra_arrays,
                             std::vector<std::vector<Cplx>> const& ket_arrays,
                             std::vector<int> const& ket_l, std::vector<int> const& ket_r,
                             std::vector<int> const& bra_l, std::vector<int> const& bra_r,
                             std::vector<int> const& dims_d,
                             std::vector<Cplx> const& l_left,
                             std::vector<Cplx> const& rho_right, int chi_right)
        {
        int nsite = (int)ket_arrays.size();
        int El = nsite>0 ? ket_l[0] : 1, EL = nsite>0 ? bra_l[0] : 1;
        // The left end is closed against the tiled cell's own LEFT transfer
        // fixed point, not by a bare trace. The bare trace is the special
        // case where every tiled tensor is exactly left-canonical, which
        // held for the old idmrg_U_ tiling but does not for idmrg_cell_raw_ (its second
        // tensor S.V.lambda_o^-1 is an isometry only to ~1e-3). Left as a
        // bare trace it breaks the exact checks outright -- confirmed on
        // the Python side first (idmrg_window.py's own _close_array_chain
        // comment): S(x=0,t=0), which must equal <Sz Sz> = 0.25 for
        // spin-1/2, came out at -0.0776. El==EL is still required (the
        // fixed point is square): site 0's own ket_l==bra_l, both equal to
        // dim(idmrg_HL_ket_)==idmrg_cell_raw_l_[0].
        if (El!=EL || (size_t)El*EL != l_left.size())
            throw std::runtime_error("Chain::td_dynamical_correlator_window: window's own "
                  "left-edge bond dimension does not match the converged "
                  "unit cell's own natural left bond dimension needed to "
                  "close S(x,t) there -- should be unreachable given "
                  "idmrg_cell_raw_l_[0]==dim(idmrg_HL_ket_) by construction");
        // The left cap X[l,L] (l: ket bond, L: bra bond) is pushed through
        // the chain one site at a time, O(chi^3 d) per site. Composing the
        // (l,L,r,R) transfer tensors of the sites instead is O(chi^6) per
        // site for the same number. The ket and bra bonds may differ, so X
        // is rectangular.
        std::vector<Cplx> left_traced = l_left;
        int Er=El, ER=EL;
        for (int site=0; site<nsite; ++site)
            {
            int d = dims_d[site], r = ket_r[site], R = bra_r[site];
            auto const& K = ket_arrays[site]; auto const& B = bra_arrays[site];
            // T[L,s,r] = sum_l X[l,L] ket[l,s,r]
            std::vector<Cplx> T((size_t)ER*d*r,Cplx(0,0));
            for (int li=0;li<Er;++li)
            for (int Li=0;Li<ER;++Li)
                {
                Cplx x = left_traced[(size_t)li*ER+Li];
                for (int s=0;s<d;++s)
                for (int ri=0;ri<r;++ri)
                    T[((size_t)Li*d+s)*r+ri] += x*K[((size_t)li*d+s)*r+ri];
                }
            // X'[r,R] = sum_{L,s} T[L,s,r] conj(bra[L,s,R])
            std::vector<Cplx> Xnew((size_t)r*R,Cplx(0,0));
            for (int Li=0;Li<ER;++Li)
            for (int s=0;s<d;++s)
            for (int ri=0;ri<r;++ri)
                {
                Cplx t = T[((size_t)Li*d+s)*r+ri];
                for (int Ri=0;Ri<R;++Ri)
                    Xnew[(size_t)ri*R+Ri] += t*std::conj(B[((size_t)Li*d+s)*R+Ri]);
                }
            left_traced = std::move(Xnew); Er=r; ER=R;
            }
        if (Er!=chi_right || ER!=chi_right)
            throw ITError("Chain::td_dynamical_correlator_window: window's own "
                  "right-edge bond dimension(s) do not match the converged "
                  "unit cell's own natural bond dimension needed to close "
                  "S(x,t) there -- see idmrg_close_array_chain's own "
                  "comment; try increasing maxm/niter so both saturate to "
                  "the same bond dimension, or a different maxm/maxiter/"
                  "etol combination for gs_energy()");
        Cplx out(0,0);
        for (int ri=0;ri<Er;++ri)
        for (int Ri=0;Ri<ER;++Ri)
            out += left_traced[(size_t)ri*ER+Ri]*rho_right[(size_t)ri*chi_right+Ri];
        return out;
        }

    // {x: <psi0|A_x|window>} for every x in x_values, at whatever time
    // `win` has already been evolved to -- C++ analogue of
    // idmrg_window.py's own snapshot_correlator, simplified to require
    // `center+x` stay within the window's own explicit range [1,win.n]
    // for every x (idmrg_window.py's own padding for x beyond the window
    // is not ported -- callers should increase n_window instead; this
    // Chain-level method raises a clear Error rather than silently
    // truncating x_values, see td_dynamical_correlator_window's own
    // caller-facing docstring in infinitechain.py). ket_arrays are read
    // directly off win's own (possibly TDVP-evolved) tensors; bra_arrays
    // are freshly built from the static, converged gauge-consistent unit
    // cell idmrg_cell_raw_ (never touched by evolution -- the SAME cell
    // idmrg_build_window tiles the ket from, which is what makes the
    // t=0 identity S(x,0)==two_point_correlator exact; building the bra
    // from the raw per-micro-step idmrg_U_ chain instead is the gauge bug
    // idmrg_build_window's own comment records), with opname_A inserted at
    // position center+x -- see idmrg_close_array_chain's own comment for
    // why these two sides deliberately don't share any ITensor Index
    // identity.
    //
    // Both closures come from iw_build_cache's own fixed points of that
    // same cell: the left one (iw_l_before_[0], the window's first
    // position is cell position 0) because the raw cell is not exactly
    // left-canonical, and the right one (iw_rho_after_[n_cell-1], since
    // win.n is always a whole number of cells) as the correct weighting
    // for "everything beyond the window". The result is divided by the
    // same contraction run over the ground state itself, so a chain
    // carrying no operator returns exactly 1: both caps are independently
    // trace-1-normalized and the left one is not the identity, so without
    // this calibration the raw overlaps are off by an arbitrary constant
    // -- measured on the Python side (idmrg_window.py's own
    // _close_array_chain), S(x=0,t=0) came out at 0.025 instead of 0.25
    // with a chi-only rescaling and -0.078 with none. The denominator
    // depends only on the cell and on win.n, never on x or on t, so it is
    // computed once here rather than per x.
    std::vector<Cplx>
    idmrg_window_snapshot_correlator(IdmrgWindow const& win, std::string const& opname_A,
                                      std::vector<int> const& x_values, int center) const
        {
        int n = win.n;
        int n_uc = idmrg_n_uc_;
        int n_cell = (int)idmrg_cell_raw_.size();
        bool ferm_A = idmrg_is_fermionic(opname_A);
        iw_build_cache();
        auto const& l_left = iw_l_before_[0];
        auto const& rho_right = iw_rho_after_[n_cell-1];
        int chi_right = iw_chis_[n_cell];

        // ket_arrays: win's own tensors, positions 1..n. Left/right link
        // Index at each position is re-derived fresh via commonIndex (or
        // the window's own true edges) rather than cached, since TDVP's
        // own SVD steps are free to re-mint internal Link Index identities
        // at every call -- see idmrg_close_array_chain's own comment.
        std::vector<std::vector<Cplx>> ket_arrays(n);
        std::vector<int> ket_l(n), ket_r(n), dims_d(n);
        for (int i=1;i<=n;++i)
            {
            Index left = (i==1) ? idmrg_HL_ket_ : commonIndex(win.psi.A(i-1),win.psi.A(i));
            Index right = (i==n) ? idmrg_HR_ket_ : commonIndex(win.psi.A(i),win.psi.A(i+1));
            Index phys = win.phys[i-1];
            ket_l[i-1] = dim(left); dims_d[i-1] = dim(phys); ket_r[i-1] = dim(right);
            ket_arrays[i-1] = idmrg_tensor_to_lpr_array(win.psi.A(i),left,phys,right);
            }

        // bra_l/bra_r: the converged cell's own natural per-position
        // dimensions -- fixed for every x/t, unlike ket_l/ket_r above
        // (which change as win.psi evolves), so built once here rather
        // than inside the x loop below.
        std::vector<int> bra_l(n), bra_r(n);
        for (int i=1;i<=n;++i)
            {
            int k = (i-1)%n_cell;
            bra_l[i-1] = idmrg_cell_raw_l_[k];
            bra_r[i-1] = idmrg_cell_raw_r_[k];
            }

        // The calibration denominator: the identical closure run over the
        // unperturbed ground state on both sides, i.e. the plain product
        // of this window's own tiled transfer tensors, closed with the
        // same two caps, applied right to left one site at a time.
        Cplx den(0,0);
        {
        std::vector<Cplx> v = rho_right;
        for (int i=n-1;i>=0;--i)
            {
            int k = i%n_cell;
            v = ic_apply_site_transfer(idmrg_cell_raw_[k],iw_chis_[k],
                                        idmrg_cell_raw_d_[k],iw_chis_[k+1],{},v);
            }
        for (size_t idx=0; idx<l_left.size(); ++idx) den += l_left[idx]*v[idx];
        if (std::abs(den) < 1e-300)
            throw std::runtime_error("Chain::td_dynamical_correlator_window: the "
                  "window's own normalization is zero -- the converged unit "
                  "cell's transfer fixed points are degenerate or the state "
                  "is not converged");
        }

        std::vector<Cplx> out(x_values.size());
        for (size_t ix=0; ix<x_values.size(); ++ix)
            {
            int x = x_values[ix];
            int pos = center+x;
            if (pos<1 || pos>n)
                throw std::runtime_error("Chain::td_dynamical_correlator_window: x_values "
                      "must keep center+x within the window's own explicit "
                      "range [1,n] -- increase n_window (idmrg_window.py's "
                      "own padding for x beyond the window is not ported "
                      "here, see idmrg_window_snapshot_correlator's own "
                      "comment)");

            std::vector<std::vector<Cplx>> bra_arrays(n);
            for (int i=1;i<=n;++i)
                {
                // bulk tensor by *cell* position, operator matrix by
                // sublattice (n_cell is a multiple of n_uc, so the two
                // agree modulo n_uc).
                int k = (i-1)%n_cell, p = (i-1)%n_uc;
                int chi_l = idmrg_cell_raw_l_[k], d = idmrg_cell_raw_d_[k];
                int chi_r = idmrg_cell_raw_r_[k];
                std::vector<Cplx> M;
                if (i==pos)
                    {
                    // idmrg_close_array_chain conjugates the bra, so
                    // whatever is applied here acts as its own ADJOINT on
                    // the result: applying A^dagger is what makes this the
                    // documented <psi|A_x ...|psi>. (Applying A itself --
                    // what this did before, mirroring idmrg_window.py's own
                    // pre-fix bra -- silently computed <psi|A^dagger_x ...>
                    // instead: invisible for every Hermitian name, exactly
                    // wrong for C/Cdag/Sp/Sm.) idmrg_op_dense's own layout
                    // is [in,out] row-major, so the adjoint is
                    // Mdag[i,o] = conj(M[o,i]).
                    auto Mop = idmrg_op_dense(p,opname_A);
                    M.assign((size_t)d*d,Cplx(0,0));
                    for (int a=0;a<d;++a)
                    for (int b=0;b<d;++b)
                        M[(size_t)a*d+b] = std::conj(Mop[(size_t)b*d+a]);
                    }
                else if (ferm_A && i<pos)
                    {
                    // opname_A's own Jordan-Wigner string, truncated at the
                    // same left reference (window site 1) that
                    // idmrg_window_apply_local_op truncates the ket's at.
                    // F is Hermitian, so applying it to the bra inserts F.
                    M = idmrg_op_dense(p,"F");
                    }
                if (M.empty())
                    bra_arrays[i-1] = idmrg_cell_raw_[k];
                else
                    {
                    // Bop[l,o,r] = sum_i M[i,o] A[l,i,r] -- ic_transfer's
                    // own operator convention.
                    std::vector<Cplx> Bop((size_t)chi_l*d*chi_r,Cplx(0,0));
                    auto const& A = idmrg_cell_raw_[k];
                    for (int lI=0;lI<chi_l;++lI)
                    for (int o=0;o<d;++o)
                    for (int rI=0;rI<chi_r;++rI)
                        {
                        Cplx acc(0,0);
                        for (int iI=0;iI<d;++iI)
                            acc += M[(size_t)iI*d+o]*A[((size_t)lI*d+iI)*chi_r+rI];
                        Bop[((size_t)lI*d+o)*chi_r+rI] = acc;
                        }
                    bra_arrays[i-1] = std::move(Bop);
                    }
                }

            // The ket carries the Schmidt matrix Y of the right bond on
            // its last tensor (idmrg_build_window) and the bra does not,
            // so the right cap is Y itself: Y Y = rho_right, the same
            // number as the fixed point on a ket without Y.
            out[ix] = idmrg_close_array_chain(bra_arrays,ket_arrays,ket_l,ket_r,
                                               bra_l,bra_r,dims_d,l_left,
                                               iw_Y_,chi_right)/den;
            }
        return out;
        }

    Args
    dmrg_args() const { return Args("Quiet",!verbose_,"Silent",!verbose_); }

    // The Hamiltonian as ITensor's dmrg() should see it: H multiplied by
    // hscale_up_, so that davidson()'s absolute 1E-10 randomization
    // threshold (iterativesolvers.h) acts at the unit scale it was
    // calibrated for rather than at the caller's. Measured with a
    // standalone build of ITensor's own dmrg() on the 6-site Heisenberg
    // chain times s, with that one test made relative to s: exact to
    // 2.7e-14 at every s from 1 to 1e-12, against 7.4e-6 at 1e-8 and 0.52
    // at 1e-10 with the stock test, while making its convergence tests
    // (Approx0, ErrGoal) relative instead changed nothing (2026-09-25
    // audit, small-units). H itself whenever hscale_up_ is 1, i.e. for
    // every Hamiltonian whose largest coefficient is 1 or more. The MPS
    // dmrg() returns is normalized, so only its energy carries the factor,
    // and every caller divides it back out, exactly; the noise term,
    // quadratic in H, gets back its unit-scale strength with it.
    MPO
    solver_hamiltonian(MPO const& H) const
        {
        if (hscale_up_==1.0) return H;
        announce_solver_scale();
        return hscale_up_*H;
        }

    // With verbose on, the sweep and per-bond lines ITensor's dmrg() prints
    // are the energies of the operator it was handed, which below unit
    // scale is hscale_up_ times the one the user set (a J=0.5 chain logged
    // -2.4936 for a returned -1.2468, and s=1e-8 logged 2^27 times the
    // returned energy; 2026-09-25b audit, finding 29). One line before each
    // scaled solve says so. A DMRGObserver dividing the sweep line back was
    // the alternative, and the weaker one: davidson()'s per-bond "I n q E"
    // lines are printed where no observer reaches (iterativesolvers.h), and
    // the observer's "%.12f" would print a physical energy below 1e-12 as
    // zero, which is exactly the regime the unit scale exists for.
    void
    announce_solver_scale() const
        {
        if (!verbose_ || hscale_up_==1.0) return;
        printfln("dmrgpy: the DMRG energies logged below are 2^%d = %.17g times "
                 "those of the operator being solved (unit scale for the local "
                 "eigensolver, see solver_hamiltonian); returned values are "
                 "divided back",(int)std::lround(std::log2(hscale_up_)),hscale_up_);
        }

    // Davidson steps per two-site solve (Sweeps::niter, read by dmrg() as
    // davidson()'s MaxIter). ITensor's own Sweeps default is 2, and with
    // davidson()'s ErrGoal of 1e-14 nearly no local solve exits early, so
    // every solve got exactly two steps. That is too few on a chain whose
    // Hamiltonian conserves a charge the sites do not (QNs are off by
    // default): the random start mixes every sector, and two steps per
    // solve drain the wrong sectors so slowly that 15 sweeps did not
    // finish. A 4-site spinless chain with hopping and a nearest-neighbour
    // interaction (ED -1.7015621187) came out anywhere from -1.6215 to
    // -1.7015621 over repeated runs, a 30-site one 1e-6 high. Four steps
    // reach ED to 1e-15 in every repeat, at about 1.5x the sweep cost;
    // three left 2e-9. davidson() still stops early on a residual below
    // 1e-12, so a converged solve costs no more than before. After the
    // first sweep of a random start the steps are those of
    // fastlocal::ground_state, with the diagonal of H as preconditioner.
    static constexpr int dmrg_niter_ = 4;

    // The steps of an excited state, and the relative residual at which its
    // local solves stop: the budget of pyitensor (DAVIDSON_NITER_PENALIZED).
    // With 4 steps the higher levels of a 4-site Hubbard chain with random
    // couplings came out 1e-5 to 5e-3 too high. With the stop, 8 spins take
    // fewer products than 4 steps did.
    static constexpr int excited_niter_ = 19;
    static constexpr double excited_residual_ = 1e-8;

    Sweeps
    make_sweeps(int ns, int maxdim) const
        {
        auto sweeps = Sweeps(ns);
        sweeps.maxdim() = maxdim;
        sweeps.cutoff() = cutoff_;
        sweeps.noise() = noise_;
        sweeps.niter() = dmrg_niter_; // see dmrg_niter_
        // Noise only in the first half of the schedule (mirrors the old
        // file-based backend's get_sweeps.h). Sweeps is 1-based -- its
        // arrays are sized nsweep+1 and ITensor's dmrg() loops
        // `for(sw=1; sw<=nsweeps; ++sw)` -- so the range that actually
        // covers the second half is [ns/2+1, ns]. The obvious-looking
        // 0-based `for (i=ns/2;i<ns;i++)` used here before silently left
        // the *final* sweep running with the full noise term, i.e. the
        // returned state and energy were always the output of a noisy
        // sweep. That is a real off-by-one, not a reproduced-on-purpose
        // quirk, and it is fixed here.
        for (int i=ns/2+1;i<=ns;i++) sweeps.setnoise(i,0.0);
        return sweeps;
        }

    Sweeps
    make_sweeps() const { return make_sweeps(nsweeps_,maxm_); }

    // In an Sz sector of electrons on spinless modes (sector_spins_) every
    // hopping skips a site, and only the noise term brings a charge that
    // is missing on two neighboring bonds into the bonds. The default noise
    // is of the order of the weights that maxm_ discards, so a missing
    // charge was cut again: a 12-orbital Hubbard chain at Nf=10, Sz=-6 and
    // maxm=40 stopped 7e-4 above the native chain, and 20 orbitals at half
    // filling and maxm=80 1.2e-4, also after 30 sweeps. The first half of
    // the schedule therefore takes at least this noise.
    void
    open_spin_charges(Sweeps& sweeps) const
        {
        if (sector_spins_.empty() || !h_skips_a_site_) return;
        for (int sw=1;sw<=sweeps.nsweep()/2;sw++)
            sweeps.setnoise(sw,std::max(sweeps.noise(sw),1e-4));
        }

    // Ground-state sweep schedule with a bond-dimension ramp: instead of
    // running every sweep at the full target maxdim, grow the bond
    // dimension geometrically over the first few sweeps and then hold it
    // at maxdim for the rest. The early sweeps are then much cheaper
    // (two-site DMRG cost is ~O(m^3)) while still doing the bulk of the
    // work of finding the right variational subspace, so the expensive
    // full-maxdim sweeps start from an already-good state -- the standard
    // ITensor sweep-table idiom (see sweeps.h's own example table).
    //
    // floor_dim is the bond dimension of an already-present starting
    // wavefunction, or 0 when starting fresh. It matters: ramping down
    // from a *converged* warm state (Chain::set_wavefunction, or
    // groundstate.py's maxde reconverge path, which re-runs at doubled
    // maxm from the previous solution) would truncate it and throw away
    // exactly the information the caller wanted kept. The ramp therefore
    // never starts below what the incoming state already carries.
    //
    // Noise: the noise term matters while the state is still being
    // built, so it starts at noise_, decays geometrically by
    // ramp_noise_decay_ per ramping sweep, and is switched off entirely
    // once the schedule reaches the full maxdim -- the final, converged
    // sweeps are noise-free. This is the standard ITensor sweep-table
    // noise ladder (see sweeps.h's own example table).
    Sweeps
    make_sweeps_ramped(int ns, int maxdim, int floor_dim) const
        {
        if (!ramp_ || ns<2 || maxdim<=1) return make_sweeps(ns,maxdim);
        int start = ramp_start_>0 ? ramp_start_ : 10;
        if (floor_dim>start) start = floor_dim;
        if (start>=maxdim) return make_sweeps(ns,maxdim);
        // The ramp spends a *fixed fraction* of the schedule growing, and
        // interpolates geometrically from start to maxdim across it, so
        // the bond dimension really does go up at (nearly) every one of
        // those sweeps. Growing as fast as possible instead -- doubling
        // each sweep until maxdim is reached, which was the first thing
        // tried here -- minimizes the number of *cheap* sweeps and so
        // gives away almost all of the speedup: on a 30-site
        // inhomogeneous Heisenberg-Hubbard chain at nsweeps=20 doubling
        // leaves only 4 of 20 sweeps below a maxdim of 150, where filling
        // half the schedule leaves 10 cheap sweeps costing a few percent
        // of a full one apiece. Measured end to end by
        // examples/groundstate/bond_dimension_ramp (BLAS pinned to one
        // thread, two dedicated cores): 2.15x at maxdim=90 and 1.7-2.0x
        // at maxdim=60 across runs, for the same energy to ~1e-8. The
        // speedup grows with maxdim, since that is what makes the ramped
        // sweeps cheap relative to the full ones.
        int nr = (int)((double)ns*ramp_fraction_);
        if (nr<1) nr = 1;
        if (nr>ns-1) nr = ns-1; // always at least one sweep at full maxdim
        auto sweeps = Sweeps(ns);
        sweeps.cutoff() = cutoff_;
        sweeps.niter() = dmrg_niter_; // see dmrg_niter_
        for (int i=0;i<ns;i++)
            {
            int m = maxdim;
            if (i<nr)
                {
                double x = std::pow((double)maxdim/(double)start,
                                    (double)i/(double)nr);
                m = (int)std::llround((double)start*x);
                if (m<1) m = 1;
                if (m>maxdim) m = maxdim;
                }
            // The noise term decays geometrically across the ramp and is
            // off entirely once the schedule reaches full maxdim, so the
            // final, converged sweeps are noise-free -- the standard
            // ITensor sweep-table noise ladder (sweeps.h's own example).
            double nz = i<nr ? noise_*std::pow(ramp_noise_decay_,i) : 0.0;
            sweeps.setmaxdim(i+1,m); // Sweeps is 1-based, see make_sweeps()
            sweeps.setnoise(i+1,nz);
            }
        return sweeps;
        }

    double
    minimum_energy()
        {
        if (!have_bandwidth_min_)
            {
            if (have_wf0_ && have_wf0_energy_) bandwidth_emin_ = wf0_energy_;
            else if (!have_wf0_) bandwidth_emin_ = gs_energy(false);
            else
                {
                // A state held without its energy is one set_wavefunction()
                // handed in (dmrgpy's set_gs()/set_initial_wf()), and
                // gs_energy(true) would sweep it in place: solve from a
                // fresh start instead and put the state back, since the
                // band edge is the Hamiltonian's, not the state's. This
                // replaces the Python-side pre-fill that did the same by
                // running excited_states(1) before every push, at the cost
                // of an upper-edge solve and an energy fluctuation it threw
                // away (2026-09-24c audit, finding 9).
                auto keep = wf0_;
                have_wf0_ = false;
                auto put_back = [&]()
                    {
                    wf0_ = keep;
                    have_wf0_ = true;
                    have_wf0_energy_ = false; // the energy is not keep's
                    };
                try { bandwidth_emin_ = gs_energy(false); }
                catch (...) { put_back(); throw; }
                put_back();
                }
            have_bandwidth_min_ = true;
            }
        return bandwidth_emin_;
        }

    double
    maximum_energy()
        {
        if (!have_bandwidth_max_)
            {
            // Reduced-effort DMRG on -H: this value is only ever consumed
            // as a spectral *bound* (scaled_hamiltonian()'s Chebyshev
            // window, excited_states()' overlap-penalty weight), never as
            // a physical result, so the full make_sweeps() ground-state
            // schedule (nsweeps_ sweeps at maxm_) is overkill. Safety:
            // DMRG is variational, so this always *under*estimates emax,
            // and scaled_hamiltonian()'s kpm_scale (default 0.7) already
            // maps the estimated spectrum only into
            // [-1/(2*kpm_scale),+1/(2*kpm_scale)] (~[-0.71,0.71]) of the
            // Chebyshev domain [-1,1] -- headroom that tolerates an emax
            // underestimate up to ~bandwidth/6 before the true spectrum
            // leaks outside [-1,1], orders of magnitude above what a few
            // sweeps at modest bond dimension miss by (the top edge of
            // -H is a low-entanglement, ferromagnet-like state). An
            // underestimate also *shrinks* the KPM moment count
            // (n ~ bandwidth/delta), so a looser solve can't backfire
            // into more moments; the residual risk of a too-tight bound
            // is caught loudly by kpm_moments_*'s divergence guard.
            auto psi = default_mps();
            auto sweeps = make_sweeps(std::min(nsweeps_,5),std::min(maxm_,20));
            auto negH = (-hscale_up_)*H_; // -H at unit scale, see solver_hamiltonian()
            announce_solver_scale();
            bandwidth_emax_ = -fastlocal::dmrg(psi,negH,sweeps,dmrg_args())/hscale_up_;
            have_bandwidth_max_ = true;
            }
        return bandwidth_emax_;
        }

    double
    bandwidth() { return maximum_energy()-minimum_energy(); }

    // The energy variance <(H-E)^2> of psi1, E = <H>, as the operator set
    // H H - 2E H + E^2: two uncompressed layers of H and nothing applied,
    // so nothing is truncated, in a sector too. Applying H truncated to
    // maxm, as before, kept E|psi> and cut the residual (H-E)|psi>, the
    // quantity measured, and read 2e-3 to 4e-2 of the variance. The floor
    // is the roundoff of numbers of order E^2.
    double
    energy_fluctuation(MPS psi1, MPO const& H) const
        {
        psi1.normalize();
        double e = innerC(psi1,H,psi1).real();
        std::vector<std::pair<Cplx,std::vector<MPO>>> terms;
        terms.push_back({Cplx(1.0),{H,H}});
        terms.push_back({Cplx(-2.0*e),{H}});
        return std::abs(operator_set_matrix_element(terms,Cplx(e*e),
                                                    psi1,psi1).real());
        }

    std::vector<MPS>
    gram_schmidt(std::vector<MPS> wfs) const
        {
        for (size_t i=1;i<wfs.size();i++)
            {
            for (size_t j=0;j<i;j++)
                {
                auto proj = innerC(wfs.at(j),wfs.at(i))*wfs.at(j);
                auto wf = sum_mps(wfs.at(i),(-1.0)*proj);
                wf.normalize();
                wfs.at(i) = wf;
                }
            }
        return wfs;
        }

    struct HamiltonianScale { MPO scaled_H; double emin, emax, scale; };

    // delta is the broadening the scale has to serve: a band narrower than
    // 10*delta is scaled as one of that width, about its own centre, so that
    // the line keeps the width delta and a space of one energy level (a
    // polarized sector, a full band) is no division by zero. emin and emax
    // stay the band edges, which fix the energy axis.
    HamiltonianScale
    scaled_hamiltonian(double kpm_scale, double delta=0.0)
        {
        double emin = minimum_energy();
        double emax = maximum_energy();
        double shift = -(emin+emax)/2.0;
        auto ampo = AutoMPO(sites_);
        ampo += shift,"Id",1;
        // through the unit scale: svdMPO's isZero skips a coefficient below
        // an absolute 1E-14, which dropped this shift, and with it the
        // whole spectrum's position, once H's band centre fell below it
        // (1.2 of the ED peak off at s=1.5e-14; 2026-09-25 audit)
        auto shift_mpo = to_mpo_unit(ampo);
        // not ITensor's sum(): the shift cancels a constant of H, and the
        // couplings left are lost in its squared weights (see sum_mpo)
        auto m = sum_mpo(H_,shift_mpo);
        double scale = std::max(emax-emin,10.0*delta)*kpm_scale;
        scale = 1.0/scale;
        m = m*scale;
        HamiltonianScale out; out.scaled_H = m; out.emin = emin; out.emax = emax; out.scale = scale;
        return out;
        }

    // Whether vi and vj are the same vector, to 1e-10 of their own size --
    // which is what lets kpm_moments take the single-vector recursion.
    // Relative, because the two vectors are A^dagger|gs> and B|gs>, never
    // normalized: the absolute ||vi-vj|| < 1e-10 this used to be declared
    // any pair of small images equal, so C[eps*Sz0,eps*Sz3] came back as
    // C[Sz3,Sz3] from eps=1.2e-10 down, and a raising-operator pair on a
    // nearly saturated state at eps=3e-8 likewise (2.0 of the peak off;
    // 2026-09-25b audit, finding 23). Strict <, so two zero vectors take the
    // full recursion, which returns their zero moments.
    bool
    same_mps(MPS const& vi, MPS const& vj, int maxm, double cutoff) const
        {
        auto d = sum_states(1.0*vi,-1.0*vj,{"MaxDim",maxm,"Cutoff",cutoff});
        double dd = sqrt(innerC(d,d).real());
        double ref = std::max(sqrt(innerC(vi,vi).real()),sqrt(innerC(vj,vj).real()));
        return dd<1e-10*ref;
        }

    // Whether the links of two MPOs run the same way at every bond, what
    // plussers() needs on QN indices
    static bool
    same_link_directions(MPO const& a, MPO const& b)
        {
        if (length(a)<2 || length(a)!=length(b)) return false;
        for (int j=1;j<length(a);++j)
            if (dir(linkIndex(a,j))!=dir(linkIndex(b,j))) return false;
        return true;
        }

    // a + b on QN indices as one direct sum (addAssumeOrth() in mpsalgs.cc
    // without its closing truncation), its centre on site 1, nothing
    // truncated.
    static MPO
    sector_direct_sum(MPO const& a, MPO const& b)
        {
        int N = length(a);
        std::vector<ITensor> P(N), Q(N); // the links of a and b into the sum's
        for (int j=1;j<N;++j)
            {
            auto r = linkIndex(a,j);
            plussers(linkIndex(a,j),linkIndex(b,j),r,P[j],Q[j]);
            }
        MPO out = a;
        for (int j=1;j<=N;++j)
            {
            ITensor x = a(j), y = b(j);
            if (j>1) { x *= dag(P[j-1]); y *= dag(Q[j-1]); }
            if (j<N) { x *= P[j]; y *= Q[j]; }
            out.ref(j) = x+y;
            }
        out.leftLim(0);
        out.rightLim(N+1);
        out.position(1);
        return out;
        }

    // A1 + A2 as one direct sum, made canonical with nothing truncated and
    // truncated once by the sweep of position(N), as "python"'s sum of MPOs.
    // ITensor's sum() truncates by the density matrix, whose squared weights
    // lose the difference of two close MPOs (relative error 7.5e-4 at a
    // difference of 1e-6 of the terms, 3e-2 at 1e-7). The norm of both
    // operands goes to site 1 first: the error of an SVD is absolute, so a
    // norm carried through the sweep would spread over the rows of the other
    // operand. A sector has the direct sum of sector_direct_sum().
    MPO
    sum_mpo(MPO const& A1, MPO const& A2) const
        {
        auto args = Args("MaxDim",std::max(maxm_,mpomaxm_),"Cutoff",cutoff_);
        MPO a = A1, b = A2;
        a.position(1);
        b.position(1);
        if (has_sector_ && !same_link_directions(a,b)) return sum(A1,A2,args);
        auto out = has_sector_ ? sector_direct_sum(a,b)
                 : cbe::direct_sum_right_canonical<MPO>(std::vector<MPO>{a,b});
        int N = length(out);
        if (has_sector_ && norm(out(1))==0.0) return 0.0*A1;
        args.add("RespectDegenerate",true); // as sum()
        if (N>1) out.position(N,args);
        return out;
        }

    // v3's nmultMPO() (unlike v2's) requires its two operands to have
    // genuinely distinct site indices -- since every MPO built on this
    // Chain shares the exact same physical Index objects (from sites_),
    // A2 needs an extra prime bump first, exactly as v3's own error
    // message for this case suggests ("You may have meant to call
    // nmultMPO(A,prime(B))") and as ITensor's own unittest/mpo_test.cc
    // ("nmultMPO") does. That leaves the *result*'s output leg at prime
    // level 2 (nmultMPO(A,prime(B)) composes A's level-0->1 map with B's
    // now-level-1->2 map, giving an overall level-0->2 operator) instead
    // of the standard level-0->1 single-application convention every other
    // MPO here uses -- e.g. custom_exp()/evoloperator() immediately
    // sum_mpo() this against plain (level-0->1) operators, which need
    // matching index structure. mapPrime(2,1) restores that convention;
    // link indices come back out at their standard level 0 regardless (see
    // the same unittest), so this only ever touches the site legs.
    MPO
    mult_mpo(MPO const& A1, MPO const& A2) const
        {
        if (sketch_from(maxLinkDim(A1)*maxLinkDim(A2),SKETCH_PRODUCT_BOND))
            {
            std::mt19937_64 own(0);
            return sketch::product(A2,A1,mpomaxm_,cutoff_,sketch_rng(own));
            }
        auto ampo = AutoMPO(sites_);
        auto out = toMPO(ampo);
        nmultMPO(A1,prime(A2),out,{"MaxDim",mpomaxm_,"Cutoff",cutoff_});
        out.mapPrime(2,1);
        return out;
        }

    // K x formed exactly (exact_apply_mpo), made canonical with nothing
    // truncated and truncated once by the sweep of position(N) at args,
    // as sum_mps_weighted(method="exact") does for a sum. The density-
    // matrix applyMPO has a floor of order 1e-8 ||K|| ||x||, which next to
    // a level (||x|| >> ||b||) is far above the residual a BiCGSTAB step
    // forms (2.58e-3 for a true 1.19e-4 on 8 sites, 2026-11-21 audit,
    // finding 17). Dense indices only.
    MPS
    exact_apply_truncated(MPO const& K, MPS const& x, Args const& args) const
        {
        auto out = exact_sum_right_canonical({exact_apply_mpo(K,x)});
        int N = length(out);
        if (N>1) out.position(N,args);
        return out;
        }

    // a + b as one direct sum, truncated once (see exact_apply_truncated):
    // ITensor's sum() truncates relative to the partial sum by
    // orthogonalize(), and the residuals of BiCGSTAB are differences that
    // cancel. Dense indices only.
    MPS
    exact_sum_truncated(MPS const& a, MPS const& b, Args const& args) const
        {
        auto out = exact_sum_right_canonical({a,b});
        int N = length(out);
        if (N>1) out.position(N,args);
        return out;
        }

    // BiCGSTAB for A x = b, by the sketch unless the compress method is
    // "deterministic". There, without a conserved sector, every product and
    // every sum is formed exactly and truncated once, as "python"'s
    // _bicstab does (17017a9, the author's pick of 2026-11-21 for v3); in
    // a sector the exact helpers cannot place QN blocks, so the recurrence
    // keeps ITensor's density-matrix applyMPO and pairwise sum().
    MPS
    bicstab(MPO const& A, MPS const& b, double tol, int max_it, Args const& args) const
        {
        if (takes_state_sketch())
            return bicstab_sketch(A,b,tol,max_it,args);
        if (has_sector_) return bicstab_truncating(A,b,tol,max_it,args);
        MPS x = b;
        MPS r_old = exact_sum_truncated(b,(-1.0)*exact_apply_truncated(A,x,args),args);
        MPS r_ = r_old;
        MPS p = r_old;
        MPS s, Ap, As, r_new;
        Cplx alpha, beta, w;
        int k = 0;
        while (k<max_it)
            {
            Ap = exact_apply_truncated(A,p,args);
            alpha = innerC(conjugate(r_old),r_) / innerC(conjugate(Ap),r_);
            s = exact_sum_truncated(r_old,(-alpha)*Ap,args);
            As = exact_apply_truncated(A,s,args);
            w = innerC(conjugate(As),s) / innerC(conjugate(As),As);
            x = exact_sum_truncated(x,exact_sum_truncated(alpha*p,w*s,args),args);
            r_new = exact_sum_truncated(s,(-w)*As,args);
            double res = std::sqrt(std::abs(innerC(conjugate(r_new),r_new).real()));
            if (res<=tol) break;
            beta = (alpha/w) * innerC(conjugate(r_new),r_) / innerC(conjugate(r_old),r_);
            p = exact_sum_truncated(r_new,beta*exact_sum_truncated(p,(-w)*Ap,args),args);
            r_old = r_new;
            k++;
            }
        return x;
        }

    // The same solve with every update one sketched sum of products
    // (sketch.h, qnsketch.h in a sector), truncated once: the port of pyitensor's _bicstab_sketch
    MPS
    bicstab_sketch(MPO const& A, MPS const& b, double tol, int max_it, Args const& args) const
        {
        std::mt19937_64 rng(0);
        int maxdim = args.getInt("MaxDim",maxm_);
        double cut = args.getReal("Cutoff",cutoff_);
        auto add = [&](std::vector<sketch::Term> const& t)
            { return compress_states(t,maxdim,cut,rng); };
        // The residual r of the recurrence leaves the true one as the
        // truncations of x add up (100 sites at maxm 32: a true 6.9e-2 of
        // ||b|| when r had converged), so a recurrence that ends starts
        // again from b - A x, as long as the true residual halves
        //
        // x is summed exactly and truncated once by SVDs (in a sector by
        // the density matrices of sum_states). A sketch drops its
        // weight in random directions, which A amplifies by the bandwidth,
        // and an SVD mostly at low energy: at 100 sites and maxm 32 the
        // residual was 5.7e-2 with x sketched too, against 2.0e-2
        auto exact_x = [&](Cplx a, MPS const& p, Cplx w, MPS const& s, MPS x)
            {
            MPS ap = p, ws = s;
            ap *= a;
            ws *= w;
            if (hasQNs(x(1))) return sum_states({x,ap,ws},args);
            x = exact_sum_right_canonical({x,ap,ws});
            x.position(length(x),args);
            return x;
            };
        MPS x = b, best = b;
        double lowest = std::numeric_limits<double>::infinity();
        for (int k=0;k<max_it;)
            {
            MPS r = add({{1.0,nullptr,&b},{-1.0,&A,&x}});
            if (state_vanishes(r)) return x;
            MPS r0 = r, p = r;
            for (;k<max_it;++k)
                {
                MPS Ap = add({{1.0,&A,&p}});
                Cplx rho = innerC(r0,r);
                Cplx alpha = rho/innerC(r0,Ap);
                MPS s = add({{1.0,nullptr,&r},{-alpha,nullptr,&Ap}});
                if (state_vanishes(s)) // x + alpha p is the solution
                    { x = exact_x(alpha,p,0.0,p,x); ++k; break; }
                MPS As = add({{1.0,&A,&s}});
                Cplx w = innerC(As,s)/innerC(As,As);
                x = exact_x(alpha,p,w,s,x);
                r = add({{1.0,nullptr,&s},{-w,nullptr,&As}});
                if (std::sqrt(std::abs(innerC(r,r).real()))<=tol) { ++k; break; }
                Cplx beta = (alpha/w)*innerC(r0,r)/rho;
                p = add({{1.0,nullptr,&r},{beta,nullptr,&p},{-beta*w,nullptr,&Ap}});
                }
            double res = residual_with(A,x,b);
            bool halved = res<0.5*lowest;
            if (res<lowest) { best = x; lowest = res; }
            if (res<=tol || !halved) break;
            }
        return best;
        }

    // the recurrence before 2026-11-21, kept for "deterministic" in a
    // conserved sector
    MPS
    bicstab_truncating(MPO const& A, MPS const& b, double tol, int max_it, Args const& args) const
        {
        MPS x = b;
        MPS r_old = sum_states(b,(-1.0)*apply_mpo(A,x,args),args);
        MPS r_ = r_old;
        MPS p = r_old;
        MPS s, Ap, As, r_new;
        Cplx alpha, beta, w;
        int k = 0;
        // a residual that is exactly zero ends the recurrence: x is the
        // solution, and the quotients of the next step are 0/0
        if (state_vanishes(r_old)) return x;
        while (k<max_it)
            {
            Ap = apply_mpo(A,p,args);
            alpha = innerC(conjugate(r_old),r_) / innerC(conjugate(Ap),r_);
            s = sum_states(r_old,(-alpha)*Ap,args);
            if (state_vanishes(s)) return sum_states(x,alpha*p,args);
            As = apply_mpo(A,s,args);
            w = innerC(conjugate(As),s) / innerC(conjugate(As),As);
            x = sum_states(x,sum_states(alpha*p,w*s,args),args);
            r_new = sum_states(s,(-w)*As,args);
            double res = std::sqrt(std::abs(innerC(conjugate(r_new),r_new).real()));
            if (res<=tol) break;
            beta = (alpha/w) * innerC(conjugate(r_new),r_) / innerC(conjugate(r_old),r_);
            p = sum_states(r_new,beta*sum_states(p,(-w)*Ap,args),args);
            r_old = r_new;
            k++;
            }
        return x;
        }

    MPO
    custom_exp(MPO const& H, Cplx z) const
        {
        auto ampo = AutoMPO(sites_);
        ampo += 1.0,"Id",1;
        auto Iden = toMPO(ampo);
        auto out = sum_mpo(Iden,z*H);
        auto H2 = mult_mpo(H,H);
        out = sum_mpo(out,(0.5*z*z)*H2);
        return out;
        }

    // exp(-i*dt*H) Taylor-expanded to (nominally) 3rd order -- *verbatim*
    // port of mpscpp2/chain_session.h's evoloperator(), including the same
    // latent bug reproduced deliberately there: H3 (H^3) is computed but
    // the z^3/6 term multiplies H2 again instead of H3. See the v2 file's
    // comment for why this is preserved rather than fixed.
    MPO
    evoloperator(MPO const& H, Cplx dt) const
        {
        auto ampo = AutoMPO(sites_);
        ampo += 1.0,"Id",1;
        Cplx z = Cplx(0.0,-1.0)*dt;
        auto Iden = toMPO(ampo);
        auto out = sum_mpo(Iden,z*H);
        auto H2 = mult_mpo(H,H);
        auto H3 = mult_mpo(H,H2); // computed to match the original; unused below, see note
        (void)H3;
        out = sum_mpo(out,(0.5*z*z)*H2);
        out = sum_mpo(out,(z*z*z/6.0)*H2); // NOTE: original uses H2 here, not H3
        return out;
        }

    std::vector<std::complex<double>>
    kpm_moments_full(MPO const& m, MPS const& vi, MPS const& vj, int n,
                      int kpmmaxm, double kpmcutoff) const
        {
        std::vector<std::complex<double>> out;
        out.reserve(n+2);
        bool use_sketch = takes_state_sketch();
        std::mt19937_64 rng(0);
        auto v = 1.0*vi;
        auto am = 1.0*vi;
        auto a = apply_mpo(m,v,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff});
        auto ap = 1.0*a;
        // legitimate moments <vj|T_k|vi> are bounded by ||vi||*||vj||
        // (NOT by the zeroth moment <vj|vi>, which can be ~0 for a
        // near-orthogonal cross-correlator pair) -- see check_kpm_moment
        double norm = innerC(vi,vi).real();
        double bound = std::sqrt(norm*innerC(vj,vj).real());
        out.push_back(innerC(vj,v));
        out.push_back(innerC(vj,a));
        // the truncation check of a pair: the a_k are the vectors of the
        // autocorrelator of vi, whose doubling identity <vi|a_2k> =
        // 2<a_k|a_k> - <vi|vi> they meet exactly when nothing is truncated,
        // as pyitensor/chain.py's PairGap
        std::vector<Cplx> norms{norm}, direct{norm};
        auto judge = [&](MPS const& x, int k)
            {
            if (2*k<=n+1) norms.push_back(innerC(x,x));
            if (k%2==0) direct.push_back(innerC(vi,x));
            };
        judge(a,1);
        for (int i=0;i<n;i++)
            {
            ap = chebyshev_step(m,a,am,kpmmaxm,kpmcutoff,use_sketch,rng);
            out.push_back(innerC(vj,ap));
            check_kpm_moment(out.back(),bound);
            judge(ap,i+2);
            am = 1.0*a;
            a = 1.0*ap;
            }
        double gap = 0.0;
        for (std::size_t k=1;k<std::min(norms.size(),direct.size());k++)
            gap = std::max(gap,std::abs(2.0*norms[k]-norms[0]-direct[k]));
        kpm_doubling_gap_ = gap/std::max(norm,1e-300);
        return out;
        }

    // From where one apply, one product of two MPOs and one sum of states
    // take the sketch, as in pyitensor/mpsalgebra.py. 30 sites at bond
    // dimension 128, one core (2026-12-17): an apply took 0.46 against
    // 0.30 s at an MPO bond of 3, 0.97 against 0.38 at 5 and 3.7 against
    // 0.78 at 11; a sum of 2, 3 and 4 states 0.38, 0.76 and 1.17 s against
    // 0.25, 0.30 and 0.34. A product is faster by the sketch at every size
    // measured: at 12 and 20 sites, bond products 4 to 25, nmultMPO took 3
    // to 15 times longer for the same operator to 1e-13 (2026-12-18b hole
    // hunt), so v3 takes it from 1, where "python" keeps 100.
    static constexpr int SKETCH_APPLY_BOND = 3;
    static constexpr int SKETCH_PRODUCT_BOND = 1;
    static constexpr int SKETCH_SUM_STATES = 2;

    // begin_sketch_stream() and end_sketch_stream() around a scope, also
    // when it throws: the loops of exponential_apply, quench,
    // evolve_and_measure and the TDVP_GSE evolutions
    struct SketchStream
        {
        Chain const& c;
        explicit SketchStream(Chain const& c) : c(c) { c.begin_sketch_stream(); }
        ~SketchStream() { c.end_sketch_stream(); }
        SketchStream(SketchStream const&) = delete;
        SketchStream& operator=(SketchStream const&) = delete;
        };

    // The generator of one sketched operation: the stream inside one,
    // `own`, which the caller seeds with 0, outside
    std::mt19937_64&
    sketch_rng(std::mt19937_64& own) const
        {
        return sketch_depth_>0 ? sketch_stream_ : own;
        }

    // Whether the sums go through the sketch of sketch.h
    bool
    takes_sketch() const
        {
        return !has_sector_ && compress_method_!="deterministic"
               && sites_.length()>1;
        }

    // The same for a sum whose terms and result are states, which has a form
    // inside the charge blocks (qnsketch.h), so a sector takes it too
    bool
    takes_state_sketch() const
        {
        return compress_method_!="deterministic" && sites_.length()>1;
        }

    bool
    state_sketch_from(int size, int start) const
        {
        return takes_state_sketch() && (compress_method_=="sketch" || size>=start);
        }

    // sum_i c_i K_i|x_i> by the sketch: that of sketch.h on dense sites, that
    // of qnsketch.h in a conserved sector, and there the density matrices and
    // the pairwise sums for terms of two sectors or a sum that vanishes
    MPS
    compress_states(std::vector<sketch::Term> const& terms, int maxdim,
                    double cutoff, std::mt19937_64& rng) const
        {
        if (!hasQNs((*terms.at(0).x)(1)))
            return sketch::compress_sum(terms,maxdim,cutoff,rng);
        MPS out;
        if (sketch::compress_blocks(terms,maxdim,cutoff,rng,out)) return out;
        auto args = Args("MaxDim",maxdim,"Cutoff",cutoff);
        std::vector<MPS> ys;
        for (auto const& t : terms)
            {
            MPS y = t.K ? density_apply_mpo(*t.K,*t.x,args) : *t.x;
            y *= t.c;
            ys.push_back(y);
            }
        return ys.size()==1 ? ys[0] : sum_states(ys,args);
        }

    // Whether an operation of this size takes it: from `start`, where it
    // is the faster one, under "auto", and always under "sketch"
    bool
    sketch_from(int size, int start) const
        {
        return takes_sketch() && (compress_method_=="sketch" || size>=start);
        }

    // 2 m|a> - |am>, as the apply and the sum truncated one after the
    // other, or as one sketched sum
    MPS
    chebyshev_step(MPO const& m, MPS const& a, MPS const& am, int kpmmaxm,
                   double kpmcutoff, bool use_sketch, std::mt19937_64& rng) const
        {
        if (use_sketch)
            return compress_states({{2.0,&m,&a},{-1.0,nullptr,&am}},
                                        kpmmaxm,kpmcutoff,rng);
        auto ap = apply_mpo(m,a,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff});
        return sum_states(2.0*ap,-1.0*am,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff});
        }

    std::vector<std::complex<double>>
    kpm_moments_accelerated(MPO const& m, MPS const& vi, int n,
                            int kpmmaxm, double kpmcutoff) const
        {
        std::vector<std::complex<double>> out;
        out.reserve(n+2);
        bool use_sketch = takes_state_sketch();
        std::mt19937_64 rng(0);
        auto a = apply_mpo(m,vi,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff});
        auto am = 1.0*vi;
        auto ap = 1.0*a;
        Cplx mu0 = innerC(vi,vi);
        Cplx mu1 = innerC(vi,a);
        // here vi==vj, so the moment bound ||vi||*||vj|| is just mu0
        double bound = std::abs(mu0);
        out.push_back(mu0);
        out.push_back(mu1);
        // the truncation check (kpm_doubling_gap): <vi|a_k> read directly
        // against the moment mu_k of the doubling formula, which agree
        // exactly when nothing is truncated; the largest difference
        // relative to mu0, mirroring pyitensor/chain.py's kpm_doubling_gap
        std::vector<Cplx> direct{mu0,mu1};
        for (int i=0;i<n/2;i++)
            {
            ap = chebyshev_step(m,a,am,kpmmaxm,kpmcutoff,use_sketch,rng);
            Cplx bk = 2.0*innerC(a,a) - mu0;
            Cplx bk1 = 2.0*innerC(a,ap) - mu1;
            out.push_back(bk);
            out.push_back(bk1);
            direct.push_back(innerC(vi,ap));
            // both moments of the step, since the pair is appended together
            check_kpm_moment(bk,bound);
            check_kpm_moment(bk1,bound);
            am = 1.0*a;
            a = 1.0*ap;
            }
        double gap = 0.0;
        auto kmax = std::min(out.size(),direct.size());
        for (std::size_t k=2;k<kmax;k++)
            gap = std::max(gap,std::abs(direct[k]-out[k]));
        kpm_doubling_gap_ = gap/std::max(std::abs(mu0),1e-300);
        return out;
        }

    // Chebyshev moments of a correctly scaled Hamiltonian (spectrum
    // inside [-1,1]) satisfy |<vj|T_k|vi>| <= ||vi||*||vj|| = `bound`
    // (passed by the caller; for the auto-correlator path that is just
    // the zeroth moment, for the cross path it is NOT -- <vj|vi> can be
    // ~0 for near-orthogonal pairs while the moments stay O(bound)).
    // Growth beyond the bound means the scaled spectrum leaked outside
    // [-1,1] (band-edge estimate too tight, or kpm_scale below 1/2 on
    // the bandwidth-centred window, where E0 sits at -1/(2*kpm_scale))
    // and the spectrum is wrong, so fail loudly instead of returning a
    // silently wrong correlator. The threshold is 1.5*bound, the same
    // factor as algebra/kpm.py's KPM_MOMENT_BOUND_FACTOR on the ED and
    // "python" routes: a correct run stays at a ratio of at most 1,
    // truncated (kpmmaxm or energy truncation) or not. It used to be
    // 1e3*(bound+1.0), which let spectra up to 109 times the true peak
    // through below kpm_scale=1/2 and was an absolute threshold for
    // operators of small norm, the moments being bilinear in vi and vj
    // (2026-09-24b audit, finding 3). One moment per call: the
    // accelerated loops check both moments of their step. Valid for a
    // Hermitian operator, which is what every caller expands
    // (general_kpm's X included).
    //
    // `throw ITError(...)` and not the `Error(...)` macro, which adds the file
    // and the line to the message. ITError derives from std::runtime_error,
    // which pybind11 turns into Python's RuntimeError, and the caller can act
    // on it: chain.py's _check_kpm_moment raises the same type and
    // message exactly (see test_kpm_energy_truncation_accuracy.py's
    // pytest.raises(RuntimeError, match="KPM moments diverging")).
    static void
    check_kpm_moment(std::complex<double> const& moment, double bound)
        {
        if (std::abs(moment) > 1.5*bound)
            throw ITError("KPM moments diverging: scaled spectrum outside [-1,1] "
                          "(a Chebyshev moment exceeds 1.5*||vi||*||vj||, which no "
                          "pole inside the window can give; the band-edge estimate "
                          "is too tight or kpm_scale is below 1/2, and increasing "
                          "kpm_scale widens the safety margin)");
        }

    std::vector<std::complex<double>>
    kpm_moments(MPO const& m, MPS const& vi, MPS const& vj, int n,
                int kpmmaxm, double kpmcutoff, bool accelerate) const
        {
        kpm_doubling_gap_ = -1.0;
        if (accelerate && same_mps(vi,vj,maxm_,cutoff_))
            return kpm_moments_accelerated(m,vi,n,kpmmaxm,kpmcutoff);
        return kpm_moments_full(m,vi,vj,n,kpmmaxm,kpmcutoff);
        }

    // -- KPM energy truncation (Sec. III-B of the paper cited at
    // kpm_dynamical_correlator_truncated() above) -- everything below is
    // new, independent machinery; nothing in the KPM section above this
    // point (scaled_hamiltonian/kpm_moments_full/kpm_moments_accelerated/
    // check_kpm_moment/kpm_moments) is read or modified by it. Public
    // (scaled_hamiltonian_gs_anchored()/kpm_energy_truncate() are exposed
    // to Python -- see bindings.cc -- so this method's own algorithm can
    // be tested directly, independent of the Chebyshev recursion it
    // plugs into, mirroring pyitensor/kpm_energy_truncation.py's own
    // standalone-testable design).
    public:

    // Ground-state-anchored rescaling (paper's own Eq. 21b): places the
    // ground state energy E0 at -(1-safety/2) and E0+Ws at +(1-safety/2),
    // where Ws=(emax-emin)*kpm_scale is the *same* window-width formula
    // scaled_hamiltonian() uses (so kpm_scale keeps the same meaning/
    // units in both) -- but anchored at E0 rather than centered on the
    // full many-body bandwidth's midpoint. Used by
    // kpm_dynamical_correlator_truncated() instead of scaled_hamiltonian():
    // shrinking kpm_scale only delivers a resolution gain if the narrowed
    // window also sits where a typical correlator's spectral weight
    // actually lives -- just above the ground state, since its Chebyshev
    // vectors are built by acting operators on |0>, not around the
    // geometric middle of the entire many-body spectrum (confirmed
    // directly while building pyitensor's own version of this: with
    // scaled_hamiltonian()'s bandwidth-midpoint centering, any kpm_scale
    // below the safe floor clips the ground state itself out of the
    // window before ever reaching a genuinely useful, narrower regime,
    // since the ground state sits at the spectrum's own edge, not its
    // middle).
    //
    // Returns (m,emin,emax,scale) with the *same* meaning downstream
    // (kpm_dynamical_correlator_truncated()'s own moment-count, and the
    // Python energy-axis reconstruction it feeds, kpmdmrg.py) as
    // scaled_hamiltonian()'s own return value, even though emin/emax are
    // no longer literally the true many-body band edges: emin=E0 (still
    // correct -- the energy axis kpmdmrg.py reconstructs is "excitation
    // energy above the ground state", i.e. E_phys-E0, unchanged), and
    // emax=E0+Ws (the actual retained window's top, which is what should
    // set the polynomial order N, not the full, unused many-body
    // bandwidth).
    HamiltonianScale
    scaled_hamiltonian_gs_anchored(double kpm_scale, double safety=0.025)
        {
        double e0 = minimum_energy();
        double w = bandwidth();
        double ws = w*kpm_scale;
        double wp = 1.0-safety/2.0;
        double a = ws/(2.0*wp);
        double scale = 1.0/a;
        double shift = -e0-wp*a;
        auto ampo = AutoMPO(sites_);
        ampo += shift,"Id",1;
        auto shift_mpo = to_mpo_unit(ampo); // as in scaled_hamiltonian()
        auto m = sum_mpo(H_,shift_mpo);
        m = m*scale;
        HamiltonianScale out; out.scaled_H = m; out.emin = e0; out.emax = e0+ws; out.scale = scale;
        return out;
        }

    // One site's worth of Eqs. (36)-(39): build an orthonormal Krylov
    // basis of dimension <= dK for the local effective Hamiltonian `PH`
    // (already positioned at this site by the caller), starting from this
    // site's current tensor `phi0`, diagonalize the dense projected
    // matrix, and return phi0 with any component whose Krylov-subspace
    // energy has |eigenvalue| >= threshold projected out, plus the
    // squared norm of the removed part (one site's contribution to
    // Eq. 40). Two deliberate departures from the paper's literal
    // Eqs. (36)-(41), matching pyitensor/kpm_energy_truncation.py's own
    // (see that module's docstring for the full rationale):
    //  - Krylov vectors are built via interleaved (modified) Gram-Schmidt
    //    -- same style as arnoldi_smallest_real() above -- rather than
    //    the paper's "compute all dK powers of H' first, then batch
    //    orthogonalize"; both build the same subspace mathematically, but
    //    interleaving is far better conditioned once vectors start
    //    converging toward H's locally dominant eigendirection.
    //  - Unlike arnoldi_smallest_real()'s Hessenberg-only bookkeeping
    //    (sufficient there since only one Ritz pair is ever extracted),
    //    every Krylov component below threshold must survive here, so
    //    the *full* dense Hermitian projected matrix is built -- but
    //    reusing the entries already computed while orthogonalizing
    //    below (see the comment on Hk_col), rather than a second,
    //    separate PH.product() pass over the whole basis: PH.product()
    //    (a full local-effective-Hamiltonian contraction) dominates this
    //    method's cost, so avoiding a redundant pass roughly halves it.
    //  - The projector keeps |eps_alpha| < threshold (both signs), not
    //    just eps_alpha < threshold as in Eq. (38): scaled_hamiltonian_
    //    gs_anchored() pins the ground state near -1 by construction, so
    //    in practice only the upper cut ever fires for a correlator's own
    //    Chebyshev vectors, but the symmetric form is used regardless
    //    since nothing here assumes which rescaling produced `PH`.
    std::pair<ITensor,double>
    kpm_local_krylov_projection(fastlocal::FastLocalMPO& PH, ITensor const& phi0, int dK, double threshold) const
        {
        double nrm = norm(phi0);
        if (nrm<1E-14) return {phi0,0.0};
        std::vector<ITensor> V;
        V.push_back(phi0/nrm);
        // Hk_col[j][i] = Hk(i,j) = <V_i|H|V_j> for i<=j: while extending
        // from V_j, w starts out as H*V_j, and each orthogonalization
        // pass below subtracts eltC(dag(Vi)*w)*Vi from it -- the *sum* of
        // those coefficients across both passes already equals
        // <V_i|H*V_j> to working precision (w's own residual component
        // along V_i is at machine-epsilon level after two passes), so
        // capturing them here needs no extra matvec. This only ever
        // yields entries for i<=j (V_j's own extension only ever
        // orthogonalizes against vectors already present, i.e. i<=j);
        // the missing i>j half is filled by Hermitian symmetry below,
        // and the one column this loop can never produce -- j=k-1, since
        // the loop stops one short of extending past the last accepted
        // vector -- gets exactly one extra PH.product() call instead of
        // the k calls the original full second pass used.
        std::vector<std::vector<Cplx>> Hk_col;
        for (int j=0;j<dK-1;++j)
            {
            ITensor w; PH.product(V.at(j),w);
            std::vector<Cplx> col(V.size(),0.0);
            for (int pass=0;pass<2;++pass)
                for (size_t i=0;i<V.size();++i)
                    {
                    Cplx c = eltC(dag(V.at(i))*w);
                    col[i] += c;
                    w -= c*V.at(i);
                    }
            Hk_col.push_back(col); // column j, entries i=0..j
            double nw = norm(w);
            if (nw<1E-12) break; // invariant subspace found; fewer than dK vectors is fine
            V.push_back(w/nw);
            }
        int k = (int)V.size();
        auto a = Index(k,TagSet("KPMEnergyTrunc,a"));
        auto Hk = ITensor(prime(a),a);
        for (int j=0;j<(int)Hk_col.size();++j)
            for (int i=0;i<(int)Hk_col[j].size();++i)
                {
                Hk.set(prime(a)(i+1),a(j+1),Hk_col[j][i]);
                if (i!=j) Hk.set(prime(a)(j+1),a(i+1),std::conj(Hk_col[j][i]));
                }
        if ((int)Hk_col.size()<k) // ran the full dK-1 extensions: last vector's own column was never formed above
            {
            ITensor w; PH.product(V.at(k-1),w);
            for (int i=0;i<k;++i)
                Hk.set(prime(a)(i+1),a(k),eltC(dag(V.at(i))*w));
            }
        Hk = 0.5*(Hk + dag(swapPrime(Hk,0,1))); // Hermitize away floating-point asymmetry
        ITensor U,D;
        diagHermitian(Hk,U,D);
        auto eig = uniqueIndex(U,Hk);
        ITensor cv(a);
        cv.set(a(1),nrm); // phi0 == nrm*V[0] == nrm*a(1) by construction
        auto ce = dag(U)*cv;
        double truncated_weight_sq = 0.0;
        for (int alpha=1;alpha<=k;++alpha)
            {
            double e = eltC(D,eig(alpha),prime(eig)(alpha)).real();
            if (std::abs(e)>=threshold)
                {
                truncated_weight_sq += std::norm(eltC(ce,eig(alpha)));
                ce.set(eig(alpha),0.0);
                }
            }
        auto new_cv = U*ce;
        ITensor new_phi;
        for (int i=0;i<k;++i)
            {
            auto coef = eltC(new_cv,a(i+1));
            if (i==0) new_phi = coef*V.at(0);
            else new_phi += coef*V.at(i);
            }
        return {new_phi,truncated_weight_sq};
        }

    // One directional pass over every site of psi (mutated in place),
    // projecting each site's local tensor via kpm_local_krylov_projection
    // and moving the orthogonality center between sites via plain
    // MPS::position() -- whose default (no MaxDim/Cutoff args, i.e. the
    // orthMPS/QR-based branch, not the DoSVDBond one) is already a
    // lossless gauge transformation, not an SVD-with-truncation one -- so
    // this sweep's own site-to-site moves never counteract the energy
    // truncation it just did. `PH` is shared across every half-sweep of
    // the whole kpm_energy_truncate() call (constructed once there),
    // as ITensor's own two-site dmrg() reuses a single LocalMPO
    // across every half-sweep of a multi-sweep run: position() only
    // needs to *extend* its cached environment by the one site the bond
    // moved past, in whichever direction, not rebuild it from scratch.
    // Returns this pass's average truncated weight per site, Eq. (40).
    double
    kpm_truncate_half_sweep(MPS& psi, fastlocal::FastLocalMPO& PH, int dK, double threshold, bool forward) const
        {
        int N = psi.length();
        double total_truncated_sq = 0.0;
        int first = forward ? 1 : N;
        int last = forward ? N : 1;
        int step = forward ? 1 : -1;
        for (int b=first; ; b+=step)
            {
            PH.position(b,psi);
            auto res = kpm_local_krylov_projection(PH,psi.A(b),dK,threshold);
            total_truncated_sq += res.second;
            psi.set(b,res.first);
            if (b==last) break;
            psi.position(b+step);
            }
        return std::sqrt(total_truncated_sq/N);
        }

    // Project high-rescaled-energy components out of a Chebyshev vector
    // `psi` (a local copy; the projected result is returned, `psi` itself
    // is untouched at the call site). `H` must be the same rescaled/
    // shifted Hamiltonian MPO used to build psi's own Chebyshev recursion
    // (H' in the paper's notation) -- NOT the bare, unscaled Hamiltonian.
    // Runs n_sweeps directional passes over the chain, alternating
    // direction each pass (matching every other sweep-based algorithm in
    // this file, e.g. ITensor's own two-site dmrg()) so the orthogonality
    // center never needs an extra, wasted end-to-end reset between
    // passes. This is the algorithm of energy_truncate() in pyitensor/
    // kpm_energy_truncation.py, with the local product of fastlocal.h
    // (ITensor's own on QN indices) and ITensor's diagHermitian; see its
    // docstring for the meaning of the returned diagnostics (Eqs. 40-41).
    std::pair<MPS,KPMTruncStats>
    kpm_energy_truncate(MPS psi, MPO const& H, int dK, int n_sweeps, double threshold) const
        {
        auto psi_before = psi;
        psi.position(1);
        fastlocal::FastLocalMPO PH(H,{"NumCenter",1});
        double avg_truncated_weight = 0.0;
        bool forward = true;
        for (int s=0;s<n_sweeps;++s)
            {
            avg_truncated_weight = kpm_truncate_half_sweep(psi,PH,dK,threshold,forward);
            forward = !forward;
            }
        double dchange = innerC(psi_before,psi_before).real()
                        + innerC(psi,psi).real()
                        - 2.0*innerC(psi_before,psi).real();
        KPMTruncStats stats; stats.avg_truncated_weight = avg_truncated_weight;
        stats.state_change_norm = std::max(dchange,0.0);
        return {psi,stats};
        }

    // psi filtered by kpm_energy_truncate() with the check of the vector it
    // removes (check_kpm_truncation): every vector of the truncated
    // recursions goes through here, t_0, t_1 and the bra included
    MPS
    kpm_filtered(MPS const& psi, MPO const& m, int dK, int n_sweeps, double threshold) const
        {
        double nrm_before = innerC(psi,psi).real();
        auto tr = kpm_energy_truncate(psi,m,dK,n_sweeps,threshold);
        check_kpm_truncation(nrm_before,tr.second.state_change_norm);
        return tr.first;
        }

    // Independent (not shared with kpm_moments_full/kpm_moments_accelerated
    // above) Chebyshev recursion with an energy-truncation call inserted
    // after every new vector is formed, before it is used for a moment or
    // fed into the next recursion step (mirrors the paper's own recursion
    // ordering, and pyitensor/chain.py's _kpm_moments_full/
    // _kpm_moments_accelerated wiring of the same call).
    // t_0 = vi, t_1 = H' t_0 and the bra vj are filtered too, the bra by
    // the same filter, so that a pair and its adjoint are read the same way
    // and an autocorrelator gives the moments of the accelerated loop.
    // Unfiltered, mu_0 and mu_1 kept the weight outside the window while
    // every later moment had lost it (2026-12-19,
    // docs/known_issue_kpm_energy_truncation_window.md).
    // The steps from t_2 on take the sketch, as in the unfiltered
    // recursions. t_1 keeps the density matrices, since the window check
    // (kpmwindow.py) compares it with a t_1 applied that way at 1e-4.
    std::vector<std::complex<double>>
    kpm_moments_truncated_full(MPO const& m, MPS const& vi0, MPS const& vj0, int n,
                      int kpmmaxm, double kpmcutoff, int dK, int n_sweeps, double threshold) const
        {
        std::vector<std::complex<double>> out;
        out.reserve(n+2);
        bool use_sketch = takes_state_sketch();
        std::mt19937_64 rng(0);
        auto vi = kpm_filtered(vi0,m,dK,n_sweeps,threshold);
        auto vj = kpm_filtered(vj0,m,dK,n_sweeps,threshold);
        auto v = 1.0*vi;
        auto am = 1.0*vi;
        auto a = density_apply_mpo(m,v,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff});
        a = kpm_filtered(a,m,dK,n_sweeps,threshold);
        auto ap = 1.0*a;
        double bound = std::sqrt(innerC(vi,vi).real()*innerC(vj,vj).real());
        out.push_back(innerC(vj,v));
        out.push_back(innerC(vj,a));
        for (int i=0;i<n;i++)
            {
            ap = chebyshev_step(m,a,am,kpmmaxm,kpmcutoff,use_sketch,rng);
            ap = kpm_filtered(ap,m,dK,n_sweeps,threshold);
            out.push_back(innerC(vj,ap));
            check_kpm_moment(out.back(),bound);
            am = 1.0*a;
            a = 1.0*ap;
            }
        return out;
        }

    // Guard on Holzner's own Eq. (41) diagnostic, which both truncated
    // moment loops below used to compute and throw away (`.first`).
    // Energy truncation is only valid while the correlator's spectral
    // weight actually fits inside the ground-state-anchored window
    // [E0,E0+Ws] that kpm_scale sets. Push kpm_scale far enough down and
    // it does not: the discarded weight is not removed but piled onto the
    // window edges, and since the resulting moments stay bounded by mu0,
    // check_kpm_moment() cannot see it either -- the spectrum comes back
    // peaked at ~0.96x the window top with several times the correct
    // amplitude and no warning at all. The sharp, unambiguous end of that
    // spectrum is the truncation annihilating the whole Chebyshev vector
    // (relative state change ~1); healthy runs on the same chain sit
    // around 0.01-0.17. Only that regime is rejected here; the band
    // between the two warns from Python, through the doubling gap of the
    // accelerated loop below and the filter applied to A|GS>
    // (kpmwindow.py, docs/known_issue_kpm_energy_truncation_window.md).
    void
    check_kpm_truncation(double norm_before, double state_change_norm) const
        {
        if (norm_before <= 0.) return;
        double rel = state_change_norm/norm_before;
        if (rel > 0.5)
            throw std::runtime_error(tinyformat::format(
                "kpm_energy_truncate: the energy truncation removed %.1f%% "
                "of a Chebyshev vector, i.e. essentially all of it -- the "
                "retained energy window is far too small for this "
                "correlator, and the moments it produces are meaningless. "
                "Raise kpm_scale, or set kpm_energy_truncate=False.",
                100.*rel));
        }

    // t_0 and t_1 filtered too, so that mu_0, mu_1 and the doubling
    // formula read the filtered vectors (kpm_moments_truncated_full)
    std::vector<std::complex<double>>
    kpm_moments_truncated_accelerated(MPO const& m, MPS const& vi0, int n,
                            int kpmmaxm, double kpmcutoff, int dK, int n_sweeps, double threshold) const
        {
        std::vector<std::complex<double>> out;
        out.reserve(n+2);
        bool use_sketch = takes_state_sketch();
        std::mt19937_64 rng(0);
        auto vi = kpm_filtered(vi0,m,dK,n_sweeps,threshold);
        auto a = density_apply_mpo(m,vi,{"MaxDim",kpmmaxm,"Cutoff",kpmcutoff});
        a = kpm_filtered(a,m,dK,n_sweeps,threshold);
        auto am = 1.0*vi;
        auto ap = 1.0*a;
        Cplx mu0 = innerC(vi,vi);
        Cplx mu1 = innerC(vi,a);
        double bound = std::abs(mu0);
        out.push_back(mu0);
        out.push_back(mu1);
        // the doubling gap of the filtered recursion, as in
        // kpm_moments_accelerated: <vi|a_k> read directly against the
        // doubled moment; kpmwindow.py judges it against its own tolerance
        std::vector<Cplx> direct{mu0,mu1};
        for (int i=0;i<n/2;i++)
            {
            ap = chebyshev_step(m,a,am,kpmmaxm,kpmcutoff,use_sketch,rng);
            ap = kpm_filtered(ap,m,dK,n_sweeps,threshold);
            Cplx bk = 2.0*innerC(a,a) - mu0;
            Cplx bk1 = 2.0*innerC(a,ap) - mu1;
            out.push_back(bk);
            out.push_back(bk1);
            direct.push_back(innerC(vi,ap));
            // both moments of the step, since the pair is appended together
            check_kpm_moment(bk,bound);
            check_kpm_moment(bk1,bound);
            am = 1.0*a;
            a = 1.0*ap;
            }
        double gap = 0.0;
        auto kmax = std::min(out.size(),direct.size());
        for (std::size_t k=2;k<kmax;k++)
            gap = std::max(gap,std::abs(direct[k]-out[k]));
        kpm_doubling_gap_ = gap/std::max(std::abs(mu0),1e-300);
        return out;
        }

    std::vector<std::complex<double>>
    kpm_moments_truncated(MPO const& m, MPS const& vi, MPS const& vj, int n,
                int kpmmaxm, double kpmcutoff, bool accelerate,
                int dK, int n_sweeps, double threshold) const
        {
        kpm_doubling_gap_ = -1.0; // not measured on the full route
        if (accelerate && same_mps(vi,vj,maxm_,cutoff_))
            return kpm_moments_truncated_accelerated(m,vi,n,kpmmaxm,kpmcutoff,dK,n_sweeps,threshold);
        return kpm_moments_truncated_full(m,vi,vj,n,kpmmaxm,kpmcutoff,dK,n_sweeps,threshold);
        }

    private:

    SiteSet sites_;
    // -- conserved sector (opt-in QN mode), see set_conserved_sector() --
    // site_types_ is what SpinX needs in order to rebuild sites_ either
    // way. dense_sites_ is the chain's own original ConserveQNs=false site
    // set, kept from construction and never rebuilt: it is what an
    // operator's matrix elements are read from without ever building that
    // operator on QN-carrying indices (see op_charge(), and why that
    // matters), what clearing the sector puts back into sites_, and what
    // promote_to_dense() rebases a sector state onto. sector_ is the
    // requested (QN name, value) list, empty whenever sector mode is off.
    std::vector<int> site_types_;
    SiteSet dense_sites_;
    std::vector<std::pair<std::string,int>> sector_;
    std::vector<int> sector_spins_; // set_conserved_sector()'s spins
    bool has_sector_ = false;
    // the truncation check of the last accelerated KPM recursion, -1 when
    // the last one did not measure it (kpm_moments_accelerated)
    mutable double kpm_doubling_gap_ = -1.0;
    // the expansions global_subspace_expand() returned unexpanded since
    // the last take_gse_rejections()
    mutable int gse_rejections_ = 0;
    mutable int sector_draws_ = 0; // varies sector_mps()'s arrangement per call
    // the seed of sector_mps()'s draws is this base plus sector_draws_: the
    // base is new for every session of the process, so new chains start
    // differently (every session drew the same start before 2026-12-06),
    // and a whole run is reproducible
    unsigned sector_seed_base_ = next_sector_seed_base();
    static unsigned
    next_sector_seed_base()
        {
        static unsigned count = 0;
        return 1234u + 104729u*(count++);
        }
    MPO H_; bool have_H_ = false;
    // The power of two bringing the largest coefficient of H_'s terms into
    // [1,2), or 1.0 when it is already 1 or more (mo_terms.h's
    // unit_scale_up()) or H_ came in as an MPO; what solver_hamiltonian()
    // multiplies H_ by.
    double hscale_up_ = 1.0;
    double hunit_ = 1.0; // the largest coefficient of H, constants left out
    double hmoving_ = 0.0; // the sum of those of the terms that move something
    double hdiagonal_ = 0.0; // and of the others, constants left out
    bool excited_open_ = false; // see excited_states()
    int excited_slow_sweeps_ = 4; // see excited_start()
    int excited_tries_ = 10; // solves of an excited state trapped in a found one
    // whether a term of H_ acts on sites further apart than two neighbours
    // (terms_skip_a_site), true when H_ came in as an MPO
    bool h_skips_a_site_ = true;
    MPS wf0_; bool have_wf0_ = false;
    double wf0_energy_ = 0.0; bool have_wf0_energy_ = false;

    bool have_bandwidth_min_ = false, have_bandwidth_max_ = false;
    double bandwidth_emin_ = 0.0, bandwidth_emax_ = 0.0;

    int maxm_ = 64; // Many_Body_Chain.maxm, so a session never sent it agrees
    int nsweeps_ = 15;
    double cutoff_ = 1e-12;
    double noise_ = 1e-1;
    int mpomaxm_ = 5000;
    bool verbose_ = false;
    // Bond-dimension ramp for the ground-state sweep schedule, see
    // set_bond_ramp()/make_sweeps_ramped(). Defaults mirror
    // Many_Body_Chain's own (manybodychain.py), which is what actually
    // drives them in practice -- these only apply if Python never calls
    // set_bond_ramp() at all.
    bool ramp_ = true;
    int ramp_start_ = 10;
    double ramp_fraction_ = 0.5;
    double ramp_noise_decay_ = 0.1;
    std::string compress_method_ = "auto"; // see set_compress_method()
    // the stream of begin_sketch_stream(), and how many are open
    mutable std::mt19937_64 sketch_stream_{0};
    mutable int sketch_depth_ = 0;
    // Ground-state solver, see set_dmrg_method(): "TWO_SITE" is ITensor's
    // dmrg(), "CBE" one-site DMRG with controlled bond expansion (cbe.h).
    // cbe_delta_ is also what the CBE-TDVP methods read.
    std::string dmrg_method_ = "TWO_SITE";
    double cbe_delta_ = 0.1;

    // -- IBC-window real-time dynamical correlator (td_dynamical_correlator_window,
    // below) -- idmrg_ground_state's own converged-environment snapshot
    // (HL/HR "as they stood entering the last executed macro-iteration",
    // and the per-sublattice U tensors solved during that same
    // macro-iteration), cached here as private Chain state -- mirrors
    // pyitensor's own IDMRGResult (see idmrg_ground_state's own doc
    // comment), but kept private rather than added to the public
    // idmrg_ground_state() pybind11 binding's return value, so that
    // binding's existing (density,converged,niter_done) 3-tuple stays
    // unchanged (same pattern as wf0_/have_wf0_ above for gs_energy()).
    bool have_idmrg_snapshot_ = false;
    int idmrg_n_uc_ = 0;
    std::vector<IdmrgAutomatonRow> idmrg_rows_; // per-sublattice automaton row, dense data (see idmrg_make_W's own comment on why never a persistent ITensor)
    std::vector<ITensor> idmrg_U_; // idmrg_U_[p]: sublattice p's converged left-canonical ket tensor (legs: idmrg_U_left_[p], Site, idmrg_U_right_[p])
    std::vector<Index> idmrg_U_left_, idmrg_U_right_; // idmrg_U_[p]'s own natural (left,right) Link Indices, as solved (see idmrg_ground_state's own capture comment for why these must be tracked explicitly rather than re-derived from tags)

    // The gauge-consistent 2-site unit cell (idmrg_theta_cell, re-gauged by
    // ic_canonicalize_cell) and its own per-position bond/physical
    // dimensions -- what every static observable on this backend tiles.
    // idmrg_cell_[k] is a (idmrg_cell_l_[k], idmrg_cell_d_[k],
    // idmrg_cell_r_[k]) row-major array, with idmrg_cell_r_[k] ==
    // idmrg_cell_l_[(k+1)%2] by construction (the cell wraps). Cell
    // position k carries sublattice k%idmrg_n_uc_.
    bool have_idmrg_cell_ = false;
    std::vector<std::vector<Cplx>> idmrg_cell_;
    std::vector<int> idmrg_cell_l_, idmrg_cell_d_, idmrg_cell_r_;
    // The Schmidt values of the outer bond of idmrg_cell_ and of
    // idmrg_cell_raw_ (ic_guided_fixed_point); empty for a loaded cell.
    std::vector<double> idmrg_cell_s_, idmrg_cell_raw_s_;
    // The SAME cell before ic_canonicalize_cell re-gauges it -- what the
    // IBC window (idmrg_build_window / idmrg_window_snapshot_correlator)
    // must tile, and deliberately NOT idmrg_cell_ above. theta's own two
    // outer legs literally ARE idmrg_HL_ket_/idmrg_HR_ket_ (the
    // environment snapshot is taken entering the very micro-step theta is
    // solved at, see the snap_* block in idmrg_ground_state), so the raw
    // cell attaches to the window's own environment caps exactly, with no
    // assumption at all; ic_canonicalize_cell's re-gauging is precisely
    // what destroys that correspondence. Same choice, and for the same
    // reason, as pyitensor/idmrg_window.py's own _window_cell picking
    // IDMRGResult.cell_raw over cell_list. The two are the same state, so
    // nothing is given up -- the price is only that the raw cell is not
    // exactly left-canonical (its second tensor S.V.lambda_o^-1 is an
    // isometry only to ~1e-3), which is why the window's own closures use
    // genuine left/right transfer fixed points plus a calibration
    // denominator (iw_build_cache / idmrg_close_array_chain) rather than
    // the bare trace a left-canonical chain would allow.
    bool have_idmrg_cell_raw_ = false;
    std::vector<std::vector<Cplx>> idmrg_cell_raw_;
    std::vector<int> idmrg_cell_raw_l_, idmrg_cell_raw_d_, idmrg_cell_raw_r_;
    // Both families of fixed points of the raw cell, cached exactly as
    // ic_build_cache caches the canonical cell's (see iw_build_cache).
    mutable bool iw_cache_valid_ = false;
    mutable std::vector<std::vector<Cplx>> iw_rho_after_, iw_l_before_;
    mutable std::vector<int> iw_chis_;
    // The Schmidt matrix of the right bond of a window (iw_build_cache).
    mutable std::vector<Cplx> iw_Y_;

    // Lazily-built, measurement-independent part of every static
    // observable on that cell (ic_build_cache): both families of fixed
    // points. Mutable because the observables themselves are const and this is a pure memoization;
    // invalidated at the top of every idmrg_ground_state() run.
    mutable bool ic_cache_valid_ = false;
    mutable std::vector<std::vector<Cplx>> ic_rho_after_, ic_l_before_;
    mutable std::vector<int> ic_chis_;

    // The very last micro-step's own 2-site local eigenproblem, kept so
    // idmrg_local_excitation_gap() can re-diagonalize that same effective
    // Hamiltonian for a second eigenpair -- C++ analogue of
    // pyitensor/idmrg.py's own IDMRGResult.local_superblock.
    bool have_idmrg_superblock_ = false;
    // Sequential multi-site VUMPS snapshot (n_uc>2) -- the per-site
    // tensors vms_onsite_expectation/vms_two_point_correlator read. Kept
    // separate from the grouped vumps_* snapshot rather than overloading
    // it: they are different representations, and a grouped consumer
    // reading a per-site list as one tensor is exactly the failure this
    // separation prevents.
    std::vector<std::vector<Cplx>> vms_AL_, vms_AR_, vms_C_, vms_AC_;
    std::vector<IdmrgAutomatonRow> vms_rows_;
    int vms_D_ = 0;
    bool have_vms_snapshot_ = false;

    ITensor idmrg_sb_HL_, idmrg_sb_HR_, idmrg_sb_W_pL_, idmrg_sb_W_pR_, idmrg_sb_theta_;
    Index idmrg_sb_HL_bra_, idmrg_sb_HL_ket_, idmrg_sb_HR_bra_, idmrg_sb_HR_ket_;
    Index idmrg_sb_phys_L_, idmrg_sb_phys_R_;
    bool idmrg_sb_have_HL_ket_ = false, idmrg_sb_have_HR_ket_ = false;
    double idmrg_sb_energy_ = 0.0;
    ITensor idmrg_HL_, idmrg_HR_; // rank-3 (bra,mpo,ket) environment operators, entering the last executed macro-iteration
    Index idmrg_HL_bra_, idmrg_HL_ket_, idmrg_HL_mpo_;
    Index idmrg_HR_bra_, idmrg_HR_ket_, idmrg_HR_mpo_;
    bool idmrg_have_HL_ = false, idmrg_have_HR_ = false; // false only if idmrg_ground_state's own maxiter<2 guard were ever bypassed -- see that method's own comment

    // -- VUMPS ground state + tangent-space excitation ansatz snapshot
    // (Chain::vumps_ground_state/vumps_excitation_energies, public,
    // above) -- mirrors the idmrg_* snapshot fields immediately above,
    // but for the mixed-gauge {AL,AR,C,GL,GR} representation VUMPS
    // produces instead of idmrg_ground_state's own per-sublattice U_list.
    bool have_vumps_snapshot_ = false;
    int vumps_D_ = 0, vumps_dg_ = 0, vumps_Dw_ = 0;
    std::vector<Cplx> vumps_AL_, vumps_AR_, vumps_C_; // (D,d_g,D)/(D,d_g,D)/(D,D), row-major
    std::vector<Cplx> vumps_GL_, vumps_GR_;           // (D,D) row-major
    std::vector<Cplx> vumps_W_;                       // (Dw,Dw,d_g,d_g) row-major, see vumps_group_automaton
    double vumps_hunit_ = 1.0; // the last vumps_ground_state()'s vx_hamiltonian_unit, for the excitation solves

    // Excitation environment -- built lazily on the first
    // vumps_excitation_energies() call (have_vumps_exc_env_ false until
    // then), cached until the next vumps_ground_state() call invalidates
    // it. See Chain::vumps_build_excitation_environment.
    bool have_vumps_exc_env_ = false;
    std::vector<Cplx> vumps_VL_; // (D*d_g, Dx) isometry, Dx=D*(d_g-1)
    std::vector<Cplx> vumps_GLfull_S_, vumps_GLfull_F_; // (D,D) each
    std::vector<Cplx> vumps_GRfull_S_, vumps_GRfull_F_;
    std::vector<std::vector<Cplx>> vumps_GLfull_pending_, vumps_GRfull_pending_; // one (D,D) per pending channel
    std::vector<Cplx> vumps_E_RL_, vumps_E_LR_;       // (D,D,D,D) mixed transfer tensors, also what vumps_build_GBL/GBR's own resolvents are built on
    std::vector<Cplx> vumps_r_RL_, vumps_l_RL_, vumps_r_LR_, vumps_l_LR_; // (D,D)
    double vumps_lam_AC_ = 0.0; // H_AC's own Rayleigh quotient on converged AC -- see vumps_build_excitation_environment's own comment

    // The channel resolvents of the momentum most recently asked for, and
    // that momentum -- see Chain::vumps_exc_resolvents. `mutable` because
    // vumps_h_eff_action/vumps_build_GBL/vumps_build_GBR are const and
    // stay const: this is a cache of something those functions would
    // otherwise recompute identically, not state of the chain.
    mutable bool have_vumps_exc_resolvents_ = false;
    mutable double vumps_exc_resolvent_k_ = 0.0;
    mutable VxResolvent vumps_exc_resolvent_L_, vumps_exc_resolvent_R_;
    };
