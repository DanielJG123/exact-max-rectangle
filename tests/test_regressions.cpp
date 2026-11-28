// Regressions from the independent reviews (issue #12 onwards); each case names its finding.
#include "choi/general_position.hpp"
#include "choi/largest.hpp"

#include <iostream>

using choi::Rational;
using choi::RealRoot;

static long failures = 0, checks = 0;
static void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 30) std::cerr << "FAILED: " << what << "\n";
}

// x times the rational s, exactly.
static RealRoot scaled(const RealRoot& x, const Rational& s) {
    RealRoot r;
    fmpq_t q;
    fmpq_init(q);
    choi::detail::to_fmpq(q, s);
    qqbar_mul_fmpq(r.raw(), x.raw(), q);
    fmpq_clear(q);
    return r;
}

template <class F>
static bool no_throw(F f, const std::string& what) {
    try {
        f();
        return true;
    } catch (const std::exception& e) {
        std::cerr << what << ": " << e.what() << "\n";
        return false;
    }
}

int main() {
    // Review 1: a bound over a single point was 0, which pruned a B1 endpoint tied with the
    // floor (area 12 at chart 4, t = 0, top 7).
    {
        using Q = Rational;
        const auto ub = choi::area_upper_bound({Q(1)}, {Q(1)}, Q(0), Q(0));
        check(ub && *ub >= 1, "the bound of 1 over the point t = 0 is below 1");
        const prs::SimplePolygon P(std::vector<prs::Point>{{-1, -2}, {2, 0}, {Q(13, 4), Q(-9, 4)}, {Q(17, 4), Q(3, 4)},
                                                           {4, Q(5, 2)}, {6, Q(7, 4)}, {Q(21, 4), 4}, {3, 3},
                                                           {Q(-7, 4), 5}, {0, Q(1, 2)}, {-3, 1}});
        choi::require_general_position(P);
        const choi::EventMap M(P);
        const choi::TypeB1 full(M, 7);
        const RealRoot floor(Q(12));
        const choi::AreaFloorScope scope(&floor);
        const choi::TypeB1 pruned(M, 7);
        check(full.maxima().size() == pruned.maxima().size(), "B1 under a floor equal to its maximum loses it");
        bool twelve = false;
        for (const auto& m : pruned.maxima()) twelve = twelve || m.area == floor;
        check(twelve, "the pruned B1 run does not report the area-12 endpoint");
    }
    // Review 1: brackets for large tangents went through a machine long and a double.
    {
        check(no_throw([] { (void)choi::angle_between(choi::Angle(0, Rational("2147483650")), choi::Angle(1, Rational(0))); },
                       "angle_between near a chart join with t = 2147483650"),
              "angle_between with a large tangent throws");
        const RealRoot x(Rational("1000000000000000000000000000000") + Rational(1, 3));
        check(RealRoot(choi::rational_strictly_above(x)) > x && RealRoot(choi::rational_strictly_below(x)) < x,
              "rational_strictly_above or below is not strict for 10^30 + 1/3");
        // A pentagon turned and scaled by (a, b) with a large tangent at a chart join: its
        // largest rectangle exists, and its area is the original's times a^2 + b^2.
        const std::vector<prs::Point> base{{0, 0}, {4, 0}, {4, 4}, {2, 1}, {0, 4}};
        const Rational M("10000000000");
        const Rational a = (2 - 3 * M) / 13, b = (3 + 2 * M) / 13;
        std::vector<prs::Point> ring;
        for (const auto& p : base) ring.emplace_back(Rational(a * p.x - b * p.y), Rational(b * p.x + a * p.y));
        const prs::SimplePolygon P0(base), P(ring);
        std::optional<choi::Rectangle> r0, r, fast;
        const bool ok = no_throw([&] { r0 = choi::largest_rectangle(P0); r = choi::largest_rectangle(P); fast = choi::largest(P, nullptr, 2); },
                                 "the turned pentagon");
        check(ok, "the turned pentagon throws");
        if (ok) {
            check(r0 && r && fast, "the turned pentagon has no largest rectangle");
            if (r0 && r) check(r->area == scaled(r0->area, Rational(a * a + b * b)),
                               "the turned pentagon's area is not the original's times a^2 + b^2");
            if (r && fast) check(r->area == fast->area && r->type == fast->type, "largest and largest_rectangle differ");
        }
    }
    // Review 1: a non-canonical rational reached FLINT unreduced (2/4 compared equal to 1/2
    // but was not ==, and kept the value 2/4).
    {
        const RealRoot h(Rational(2, 4)), g(Rational(1, 2));
        check(h == g && compare(h, g) == 0 && h.rational_value() == Rational(1, 2), "RealRoot(2/4) is not RealRoot(1/2)");
    }
    std::cout << "test_regressions: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
