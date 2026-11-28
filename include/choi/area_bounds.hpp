// Certified upper bounds on area functions, for pruning in largest() (spec/08 and
// spec/rectangle_area_pruning_design.md section 6).
//
// A separate handler: it is passed an area function A(t) = N(t) / D(t) on a chart's
// parameter range and returns a rigorous upper bound on |A| there, or nothing if it cannot
// (fails open). It knows nothing of contacts or types, so any solver with a rational area
// function can use it. Bounds come from FLINT arb ball arithmetic: the range is split into
// pieces, N and D are evaluated on each piece's ball, and a piece whose denominator ball
// contains 0 is split again, up to a depth limit. The unbounded tail t in [T, infinity) is
// mapped to s = T / t in (0, 1].
//
// The incumbent: largest() publishes the area of the best certified rectangle so far through
// area_floor(). Solvers may then skip work that provably cannot exceed it. Null (the
// default) means no pruning, so every other caller is unaffected. The floor is per thread:
// with several threads (parallel.hpp) each worker sets its own copy of the running best.
#pragma once

#include "choi/rotation.hpp"

#include <flint/arb.h>
#include <flint/arb_poly.h>

#include <optional>
#include <vector>

namespace choi {

inline const RealRoot*& area_floor() {
    static thread_local const RealRoot* floor = nullptr;
    return floor;
}
// Sets area_floor() for a scope.
struct AreaFloorScope {
    explicit AreaFloorScope(const RealRoot* f) : saved_(area_floor()) { area_floor() = f; }
    ~AreaFloorScope() { area_floor() = saved_; }
    AreaFloorScope(const AreaFloorScope&) = delete;
    AreaFloorScope& operator=(const AreaFloorScope&) = delete;

   private:
    const RealRoot* saved_;
};

namespace area_bound_detail {
constexpr slong prec = 64;

inline void to_arb_poly(arb_poly_t out, const Poly& p) {
    arb_poly_zero(out);
    fmpq_t q;
    fmpq_init(q);
    arb_t c;
    arb_init(c);
    for (size_t i = 0; i < p.size(); ++i) {
        detail::to_fmpq(q, p[i]);
        arb_set_fmpq(c, q, prec);
        arb_poly_set_coeff_arb(out, static_cast<slong>(i), c);
    }
    arb_clear(c);
    fmpq_clear(q);
}

// Upper bound of |N / D| on the ball x, splitting [lo, hi] (as arf) while D's ball meets 0.
inline bool piece_bound(const arb_poly_t N, const arb_poly_t D, const arf_t lo, const arf_t hi, int depth, arb_t acc) {
    arb_t x, n, d, r;
    arb_init(x);
    arb_init(n);
    arb_init(d);
    arb_init(r);
    arb_set_interval_arf(x, lo, hi, prec);
    arb_poly_evaluate(n, N, x, prec);
    arb_poly_evaluate(d, D, x, prec);
    bool ok;
    if (arb_contains_zero(d)) {
        ok = false;
        if (depth > 0) {
            arf_t mid;
            arf_init(mid);
            arf_add(mid, lo, hi, prec, ARF_RND_DOWN);
            arf_mul_2exp_si(mid, mid, -1);
            ok = piece_bound(N, D, lo, mid, depth - 1, acc) && piece_bound(N, D, mid, hi, depth - 1, acc);
            arf_clear(mid);
        }
    } else {
        arb_abs(n, n);
        arb_abs(d, d);
        arb_div(r, n, d, prec);
        arb_max(acc, acc, r, prec);
        ok = arb_is_finite(r);
    }
    arb_clear(x);
    arb_clear(n);
    arb_clear(d);
    arb_clear(r);
    return ok;
}

// Upper bound of |N / D| for t in [lo, hi], split into `pieces` equal parts.
inline bool range_bound(const Poly& Np, const Poly& Dp, const arf_t lo, const arf_t hi, arb_t acc) {
    arb_poly_t N, D;
    arb_poly_init(N);
    arb_poly_init(D);
    to_arb_poly(N, Np);
    to_arb_poly(D, Dp);
    const int pieces = 8;
    arf_t a, b, step;
    arf_init(a);
    arf_init(b);
    arf_init(step);
    arf_sub(step, hi, lo, prec, ARF_RND_UP);
    arf_div_si(step, step, pieces, prec, ARF_RND_UP);
    bool ok = true;
    for (int k = 0; k < pieces && ok; ++k) {
        arf_mul_si(a, step, k, prec, ARF_RND_DOWN);
        arf_add(a, a, lo, prec, ARF_RND_DOWN);
        if (k + 1 == pieces) {
            arf_set(b, hi);
        } else {
            arf_mul_si(b, step, k + 1, prec, ARF_RND_UP);
            arf_add(b, b, lo, prec, ARF_RND_UP);
        }
        if (arf_cmp(a, lo) < 0) arf_set(a, lo);  // the pieces cover [lo, hi]
        ok = piece_bound(N, D, a, b, 6, acc);
    }
    arf_clear(a);
    arf_clear(b);
    arf_clear(step);
    arb_poly_clear(N);
    arb_poly_clear(D);
    return ok;
}
}  // namespace area_bound_detail

// A rigorous upper bound on |N(t) / D(t)| for t in [lo, hi] (hi: nullopt for infinity), as a
// double rounded up; nullopt if it cannot be bounded (fails open: the caller must not prune).
// An identically zero numerator gives 0: the quotient is 0 wherever it is defined (callers
// never evaluate it where a denominator vanishes). An identically zero denominator fails open.
inline std::optional<double> area_upper_bound(const Poly& N0, const Poly& D0, const Rational& lo,
                                              const std::optional<Rational>& hi) {
    using namespace area_bound_detail;
    const Poly N = trim(N0), D = trim(D0);
    if (D.empty()) return std::nullopt;  // first: 0/0 fails open too (review 1 follow-up)
    if (N.empty()) return 0.0;
    arb_t acc;
    arb_init(acc);
    arb_zero(acc);
    arf_t a, b;
    arf_init(a);
    arf_init(b);
    fmpq_t q;
    fmpq_init(q);
    bool ok = true;
    // Finite part: [lo, hi] or [lo, T] with T = max(lo, 1).
    const Rational T = hi ? *hi : (lo > 1 ? lo : Rational(1));
    detail::to_fmpq(q, lo);
    arf_set_fmpq(a, q, prec, ARF_RND_DOWN);
    detail::to_fmpq(q, T);
    arf_set_fmpq(b, q, prec, ARF_RND_UP);
    // A range of one point (lo = hi) is evaluated at that point, not skipped: skipping left the
    // bound at 0 and pruned a maximum tied with the floor (review #12).
    if (arf_cmp(a, b) <= 0) ok = range_bound(N, D, a, b, acc);
    if (ok && !hi) {
        // Tail t in [T, infinity): t = T / s, s in (0, 1]. N(T / s) = s^-dN Nr(s) with
        // Nr(s) = sum n_i T^i s^(dN - i); the ratio is s^(dD - dN) Nr / Dr, bounded on [0, 1]
        // only if dN <= dD.
        const size_t dN = N.size() - 1, dD = D.size() - 1;
        if (dN > dD) {
            ok = false;
        } else {
            Poly Nr(dD + 1, Rational(0)), Dr(dD + 1, Rational(0));
            Rational Ti = 1;
            for (size_t i = 0; i <= dD; ++i) {
                if (i < N.size()) Nr[dD - i] = N[i] * Ti;  // includes the factor s^(dD - dN)
                Dr[dD - i] = D[i] * Ti;
                Ti *= T;
            }
            arf_zero(a);
            arf_one(b);
            ok = range_bound(Nr, Dr, a, b, acc);
        }
    }
    std::optional<double> out;
    if (ok && arb_is_finite(acc)) {
        arf_t ub;
        arf_init(ub);
        arb_get_ubound_arf(ub, acc, prec);
        out = arf_get_d(ub, ARF_RND_UP);
        arf_clear(ub);
    }
    fmpq_clear(q);
    arf_clear(a);
    arf_clear(b);
    arb_clear(acc);
    return out;
}

// A double at most the root's value (for comparisons with upper bounds).
inline double lower_double(const RealRoot& r) {
    arb_t x;
    arb_init(x);
    r.enclosure(x, 64);
    arf_t lb;
    arf_init(lb);
    arb_get_lbound_arf(lb, x, 64);
    const double d = arf_get_d(lb, ARF_RND_DOWN);
    arf_clear(lb);
    arb_clear(x);
    return d;
}

// A rational at most the root's value, and one at least it.
inline Rational rational_below(const RealRoot& r) {
    arb_t x;
    arb_init(x);
    r.enclosure(x, 64);
    arf_t lb;
    arf_init(lb);
    arb_get_lbound_arf(lb, x, 64);
    fmpq_t q;
    fmpq_init(q);
    arf_get_fmpq(q, lb);
    const Rational out = detail::from_fmpq(q);
    fmpq_clear(q);
    arf_clear(lb);
    arb_clear(x);
    return out;
}
inline Rational rational_above(const RealRoot& r) {
    arb_t x;
    arb_init(x);
    r.enclosure(x, 64);
    arf_t ub;
    arf_init(ub);
    arb_get_ubound_arf(ub, x, 64);
    fmpq_t q;
    fmpq_init(q);
    arf_get_fmpq(q, ub);
    const Rational out = detail::from_fmpq(q);
    fmpq_clear(q);
    arf_clear(ub);
    arb_clear(x);
    return out;
}

}  // namespace choi
