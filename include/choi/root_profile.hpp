// Optional counters and timers for root finding and exact algebraic arithmetic (issue #165).
//
// Compiled in only when CHOI_ROOT_PROFILE is defined (the experiment_root_profile target);
// otherwise every macro below expands to nothing, so the library and its tests are unchanged.
// Times are inclusive wall-clock nanoseconds: a scope nested in another is counted in both.
#pragma once

#ifdef CHOI_ROOT_PROFILE
#include <array>
#include <atomic>
#include <chrono>
#include <cstddef>

namespace choi::rootprof {

enum Counter : std::size_t {
    RootsAll,        // RealRoot::real_roots_impl, all real roots (memo misses and hits)
    RootsNonneg,     // RealRoot::real_roots_impl, nonnegative roots only
    NonnegPrefilter, // nonneg_real_roots answered by its O(d) pre-filters, without FLINT
    MemoHit,         // a roots memo answered the call
    Deg1,            // primitive polynomial degree, on memo misses
    Deg2,
    Deg3,
    Deg4,
    Deg5Plus,
    QuadNegDisc,     // append_quad_roots: no real roots
    QuadZeroDisc,    //   a double rational root
    QuadSquareDisc,  //   two rational roots
    QuadIrrational,  //   irrational roots, from the quadratic formula in Arb (timed)
    CircleStripped,  // degree >= 3: the factor t^2 + 1 divided out before the rest
    HighSturmSkip,   // degree >= 3: no (nonnegative) real root by Descartes or Sturm
    HighFactor,      // degree >= 3: fmpz_poly_factor (timed)
    HighQqbar,       // degree >= 3: qqbar_roots_fmpz_poly on a factor of degree >= 3 (timed)
    RootCompare,     // RealRoot comparison (qqbar_cmp_re) (timed)
    RootEqual,       // RealRoot equality (qqbar_equal) (timed)
    FieldNew,        // a new Field (cache miss in field_for) (timed)
    FvPolynomial,    // FieldValue::polynomial (timed)
    FvMul,           // FieldValue operator* (timed)
    FvDiv,           // FieldValue operator/ (timed)
    FvSgnRefine,     // FieldValue sgn past the 64-bit ball (timed)
    FvToRoot,        // FieldValue::to_root, qqbar_evaluate_fmpq_poly (timed)
    PolySignExact,   // FieldValue::poly_sign fell back to exact evaluation
    NumCounters
};

inline const char* name(Counter c) {
    static const char* const names[NumCounters] = {
        "roots_all", "roots_nonneg", "nonneg_prefilter", "memo_hit", "deg1", "deg2", "deg3", "deg4",
        "deg5plus", "quad_neg_disc", "quad_zero_disc", "quad_square_disc", "quad_irrational",
        "circle_stripped", "high_sturm_skip", "high_factor", "high_qqbar", "root_compare", "root_equal", "field_new",
        "fv_polynomial", "fv_mul", "fv_div", "fv_sgn_refine", "fv_to_root", "poly_sign_exact"};
    return names[c];
}

struct Stats {
    std::array<std::atomic<long long>, NumCounters> count{};
    std::array<std::atomic<long long>, NumCounters> ns{};
};
inline Stats& stats() {
    static Stats s;
    return s;
}
inline void reset() {
    for (std::size_t i = 0; i < NumCounters; ++i) {
        stats().count[i] = 0;
        stats().ns[i] = 0;
    }
}
inline void bump(Counter c) { stats().count[c].fetch_add(1, std::memory_order_relaxed); }

class Scope {
   public:
    explicit Scope(Counter c) : c_(c), t0_(std::chrono::steady_clock::now()) {}
    ~Scope() {
        const auto dt = std::chrono::steady_clock::now() - t0_;
        stats().count[c_].fetch_add(1, std::memory_order_relaxed);
        stats().ns[c_].fetch_add(std::chrono::duration_cast<std::chrono::nanoseconds>(dt).count(),
                                 std::memory_order_relaxed);
    }
    Scope(const Scope&) = delete;
    Scope& operator=(const Scope&) = delete;

   private:
    Counter c_;
    std::chrono::steady_clock::time_point t0_;
};

}  // namespace choi::rootprof

#define CHOI_RP_CAT2(a, b) a##b
#define CHOI_RP_CAT(a, b) CHOI_RP_CAT2(a, b)
// The counter is an expression over the names above, e.g. CHOI_RP_SCOPE(nonneg ? RootsNonneg : RootsAll).
#define CHOI_RP_COUNTER(c) ([&] { using namespace ::choi::rootprof; return Counter(c); }())
#define CHOI_RP_SCOPE(c) const ::choi::rootprof::Scope CHOI_RP_CAT(choi_rp_scope_, __LINE__)(CHOI_RP_COUNTER(c))
#define CHOI_RP_BUMP(c) ::choi::rootprof::bump(CHOI_RP_COUNTER(c))
#else
#define CHOI_RP_SCOPE(c) ((void)0)
#define CHOI_RP_BUMP(c) ((void)0)
#endif
