// Regressions from the independent reviews (issue #12 onwards); each case names its finding.
#include "choi/general_position.hpp"
#include "choi/largest.hpp"
#include "choi/maintained_staircase.hpp"
#include "notched_ring.hpp"
#include "singleton_boundary_cases.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <map>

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
        const bool ok = no_throw([&] { r0 = choi::largest_rectangle_full(P0); r = choi::largest_rectangle_full(P); fast = choi::largest(P, nullptr, 2); },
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
    using Q = Rational;
    // The largest rectangle of a ring (full and pruned solvers agree) has the given area.
    auto largest_is = [](const std::vector<prs::Point>& ring, const RealRoot& area, const std::string& what) {
        const prs::SimplePolygon P(ring);
        choi::require_general_position(P);
        std::optional<choi::Rectangle> r, fast;
        if (!no_throw([&] { r = choi::largest_rectangle_full(P); fast = choi::largest(P, nullptr, 2); }, what)) {
            check(false, what + " throws");
            return;
        }
        check(r && r->area == area, what + ": largest_rectangle's area is wrong");
        check(fast && fast->area == area, what + ": largest's area is wrong");
    };
    // Review 3: B3 missed the end where a second vertex reaches the top side.
    largest_is({{0, 0}, {1800, -18}, {4020, -11}, {4031, 800}, {4000, 1800}, {4019, 2407}, {4020, 3017}, {3100, 3021},
                {2900, 3000}, {2000, 3014}, {650, 3000}, {50, 3022}, {-20, 3010}, {-12, 1600}},
               RealRoot(Q(12000000)), "review 3, B3 second top contact");
    // Review 4: F skipped a stationary maximum at a chart boundary.
    largest_is({{-2003, -1998}, {-1997, -2002}, {1995, -2006}, {2005, -1994}, {2001, 1998}, {1999, 2002}, {-1993, 2006},
                {-2007, 1994}},
               RealRoot(Q(16000000)), "review 4, F at a chart boundary");
    // Review 3: B3 lost a root to an inactive shape; the area-12 B3 rectangle at top 8.
    {
        const prs::SimplePolygon P(std::vector<prs::Point>{{Q(-31, 6), Q(31, 3)}, {0, 0}, {1, -3}, {5, -2}, {6, 1}, {4, 2},
                                                           {7, 3}, {6, 6}, {Q(3, 2), 3}, {-3, 7}});
        const choi::EventMap M(P);
        bool twelve = false;
        if (no_throw([&] {
                const choi::TypeB3 b(M, 8);
                for (const auto& m : b.maxima()) twelve = twelve || m.area == RealRoot(Q(12));
            }, "review 3, B3 inactive shape"))
            check(twelve, "review 3: B3 at top 8 does not report the area-12 rectangle");
        else
            check(false, "review 3: B3 at top 8 throws");
        // The same ring crashed with a stale foot edge at coincident ray events (a ray from a
        // point outside P).
        check(no_throw([&] { (void)choi::largest_rectangle_full(P); (void)choi::largest(P, nullptr, 2); }, "review 3 ring"),
              "review 3: the solvers throw on the inactive-shape ring");
    }
    // Review 3: a C endpoint where a reflex vertex's edges cut into the rectangle just inside
    // the interval was reported (rectangle 32, 13, 0, 8 at chart 0, t = 0).
    {
        const prs::SimplePolygon P(std::vector<prs::Point>{{Q(-1, 16), Q(1, 2)}, {Q(1, 4), -2}, {1, Q(-3, 10)}, {4, 0},
                                                           {2, Q(-1, 2)}, {3, -3}, {8, -2}, {9, 1}, {4, 3}, {2, Q(17, 5)},
                                                           {1, 3}, {-2, 5}, {-3, Q(4, 5)}, {0, 1}});
        const choi::EventMap M(P);
        bool bad = false;
        if (no_throw([&] {
                const choi::TypeC C(M, 10);
                for (const auto& m : C.maxima())
                    bad = bad || (m.id == std::vector<int>{32, 13, 0, 8} && m.th.q % 4 == 0 && m.th.t == RealRoot(Q(0)) && m.side > 0);
            }, "review 3, C notch"))
            check(!bad, "review 3: C reports an endpoint that is infeasible just inside its interval");
        else
            check(false, "review 3: C at top 10 throws");
    }
    // Review 2: a vertex on u's horizontal line behind the left foot is not degenerate.
    {
        const prs::SimplePolygon P(std::vector<prs::Point>{{-5, Q(-11, 2)}, {-4, -4}, {Q(-7, 2), 2}, {Q(-3, 2), Q(5, 2)}, {-2, -4},
                                                           {5, -6}, {6, 3}, {1, 4}, {0, 0}, {-1, 5}, {-6, 4}, {Q(-13, 2), 0}});
        check(no_throw([&] { (void)choi::staircase(P, 8, 0, Rational(0)); }, "review 2, hidden aligned vertex"),
              "review 2: the fixed-angle staircase rejects a hidden aligned vertex");
    }
    // Review 4: direct TypeF on a clockwise ring mixed caller and stored edge indices; the
    // reversed ring must give the same candidates' best area.
    {
        std::vector<prs::Point> ring{{0, 0}, {5, 0}, {6, 3}, {2, 5}, {-1, 2}};
        auto best_f = [](const std::vector<prs::Point>& r) {
            const prs::RayShooter ray(r);
            std::optional<RealRoot> best;
            for (const auto& c : choi::TypeF(ray).run())
                if (!best || c.area > *best) best = c.area;
            return best;
        };
        std::optional<RealRoot> ccw, cw;
        const bool ok = no_throw([&] { ccw = best_f(ring); std::reverse(ring.begin(), ring.end()); cw = best_f(ring); },
                                 "review 4, clockwise TypeF");
        check(ok && ccw && cw && *ccw == *cw, "review 4: TypeF on the clockwise ring differs or throws");
    }
    // Review 4: the triangle whose F case (2) shot along the foot edge (fixed by #25).
    check(no_throw([] {
              const prs::SimplePolygon P(std::vector<prs::Point>{{0, 0}, {4, -4}, {10, 5}});
              const auto r = choi::largest_rectangle_full(P);
              const auto f = choi::largest(P, nullptr, 4);
              if (!r || !f || !(r->area == f->area)) throw std::runtime_error("the solvers disagree");
          }, "review 4 triangle"),
          "review 4: the triangle throws");
    // Issue #42: a family feasible at one orientation only (its condition -(t - 3/4)^2 has a
    // double root) is reported there, as a singleton, by both modes of the engine.
    {
        const prs::SimplePolygon P(std::vector<prs::Point>{{0, 0}, {4, 0}, {4, 4}, {2, 1}, {0, 4}});
        const choi::EventMap M(P);
        // The double root at 3/4, inside a window. (At a window boundary, such as the rotation's
        // start 2/3, the engine does not look: spec/03 3.33.)
        for (const Q root : {Q(3, 4)}) {
        auto gen = [root](const choi::DoubleStaircase&, const choi::Angle&, std::vector<choi::Family>& out) {
            choi::Family f;
            f.id = {0};
            f.anchors = {choi::vertex_anchor(choi::StaircaseSide::Low, 0)};
            f.rect = [](int) {
                return std::array<choi::Frac, 4>{choi::frac({}), choi::frac({}), choi::frac({Q(0), Q(1), Q(0), Q(1)}), choi::frac({Q(1)})};
            };
            f.conditions = [root](int q) {
                return q == 3 ? std::vector<choi::Poly>{{-root * root, 2 * root, Q(-1)}} : std::vector<choi::Poly>{{Q(-1)}};
            };
            out = {f};
        };
        auto update = [](const choi::DoubleStaircase&, const choi::Angle&, choi::FamilyChanges&) {};
        for (bool recompute : {false, true}) {
            const choi::FamilyEngine e(M, 3, gen, update, recompute);
            bool found = false;
            for (const auto& m : e.maxima()) found = found || (m.th.t == RealRoot(root) && m.endpoint && m.side == 0);
            check(found && e.maxima().size() == 1, std::string("issue #42: the engine (") + (recompute ? "recompute" : "incremental") +
                                                       ") does not report the singleton at t = " + root.get_str() + " alone");
        }
        }
    }
    {
        std::ostringstream log;
        const bool ok = choi_test::structural_singletons(log);
        if (!ok) std::cerr << log.str();
        check(ok, "issue #85: structural singleton or hand-over classification differs");
    }
    // Issue #45: B3 missed a corner end where the area grows up to the end of I (no theta_Z):
    // notched(1, 500), top 10, the top-right corner on edge 8, the bottom-left at vertex 2,
    // area 1.604981 at chart 0, t 0.282151.
    {
        const prs::SimplePolygon P(choi_test::notched(1, 500));
        const choi::EventMap M(P);
        bool found = false;
        if (no_throw([&] {
                const choi::TypeB3 b(M, 10);  // named: a temporary's maxima() would dangle in the loop
                for (const auto& m : b.maxima())
                    found = found || (std::abs(m.area.approx() - 1.604981) < 1e-6 && std::abs(m.th.t.approx() - 0.282151) < 1e-6);
            }, "issue #45"))
            check(found, "issue #45: B3 at top 10 does not report the corner end at the end of I");
        else
            check(false, "issue #45: B3 at top 10 throws");
    }
    // Issue #45: a corner end with a local minimum of the area between it and the nearest
    // theta_Z: star(12, 207, 0.05), top 2, right 0, the midpoint on edge 4, area 0.0310719 at
    // chart 3, t 2.171244.
    {
        // star(12, 207, 0.05) as MinGW-w64 GCC generates it, written out exactly: the generator's
        // std::uniform_real_distribution differs between standard libraries.
        const std::vector<std::pair<double, double>> ring{
            {0x1.9bbe293b9163cp-3, 0x1.db2f254ad4657p-8},   {0x1.11599654d1a17p-1, 0x1.75b927521e45bp-1},
            {0x1.0194186ebe9dap-6, 0x1.c38bbffe71c4fp-4},   {-0x1.738664f40846ap-3, 0x1.cf017d4d11c57p-2},
            {-0x1.d69f32e478803p-2, 0x1.d72ce92b04c8ap-2},  {-0x1.124f9b99f3417p-4, 0x1.237f56953b635p-7},
            {-0x1.eaaa8ca7e8918p-1, -0x1.5b914a911fed1p-4}, {-0x1.ec30072f84f0cp-4, -0x1.04c1daf762d78p-3},
            {-0x1.90269b6a2bd4fp-5, -0x1.855f49ea3551bp-3}, {0x1.79a112d9d9711p-5, -0x1.0620d8e86444ap-3},
            {0x1.42bc2f244e2c6p-1, -0x1.fc6a8ef176f43p-2},  {0x1.1ef8dfaebee33p-1, -0x1.48082fca203bfp-2}};
        const prs::SimplePolygon P(ring);
        const choi::EventMap M(P);
        bool found = false;
        if (no_throw([&] {
                const choi::TypeB3 b(M, 2);  // named: a temporary's maxima() would dangle in the loop
                for (const auto& m : b.maxima())
                    found = found || (m.edge == 4 && m.right == 0 && std::abs(m.th.t.approx() - 2.171244) < 1e-6);
            }, "issue #45 (2)"))
            check(found, "issue #45: B3 at top 2 does not report the corner end past a local minimum");
        else
            check(false, "issue #45: B3 at top 2 throws");
    }
    // Issue #3: with collinear vertices (three on y = 1, an edge on x = 0), type D reported a
    // rectangle outside P (area 18.6); candidates are now checked exactly, and the answer is the
    // perturbation limit's 16.68 (type C).
    {
        const prs::SimplePolygon P(std::vector<prs::Point>{{5, 1}, {2, 2}, {0, 1}, {0, 3}, {-3, 4}, {-4, 1}, {-2, -1}, {0, -2}, {1, -4}, {3, -2}, {3, 0}});
        std::optional<choi::Rectangle> r, f;
        if (no_throw([&] { r = choi::largest_rectangle_full(P); f = choi::largest(P, nullptr, 2); }, "issue #3 lattice 26"))
            check(r && f && std::abs(r->area.approx() - 16.68) < 1e-9 && r->area == f->area,
                  "issue #3: lattice 26's largest rectangle is not 16.68 in both solvers");
        else
            check(false, "issue #3: lattice 26 throws");
    }
    // Issue #3 (spec/03 3.36): in general position, a merge and a ray event at one angle left a
    // wrong staircase (a step lost its oblique edge). Every gap of every maintained staircase
    // must equal the one built exactly there.
    {
        const prs::SimplePolygon P(std::vector<prs::Point>{{2, 1}, {0, 1}, {-2, 3}, {-2, 2}, {-4, 0}, {-1, -3}, {0, -2}, {3, -1}});
        check(!choi::collinear_triple(P), "issue #3 lattice: the polygon is in general position");
        const choi::EventMap M(P);
        long gaps = 0, wrong = 0;
        for (int u = 0; u < P.size(); ++u) {
            if (!P.is_reflex(u)) continue;
            choi::MaintainedStaircase S(M, u);
            choi::Angle prev = S.start();
            for (;;) {
                const auto nx = S.peek();
                const choi::Angle until = nx ? *nx : S.end();
                if (prev < until) {
                    const choi::Angle s = choi::angle_between(prev, until);
                    if (s.t.is_rational()) {
                        const auto R = choi::staircase(P, M.V(u), u, s.quadrant(), s.t.rational_value());
                        const auto mine = S.steps();
                        bool same = mine.size() == R.steps.size();
                        for (size_t i = 0; same && i < mine.size(); ++i)
                            same = mine[i].a == R.steps[i].a && mine[i].b == R.steps[i].b && mine[i].oblique == R.steps[i].oblique;
                        ++gaps;
                        wrong += !same;
                    }
                }
                if (!nx) break;
                prev = until;
                while (S.peek() && *S.peek() == until) S.process_next();
            }
        }
        check(gaps > 0 && wrong == 0, "issue #3: a maintained staircase differs from the exact one after coincident changes");
    }
    // Issue #59: a type whose every candidate fails the containment check has no entry in the
    // per-type results, so largest_rectangles_by_type never takes front() of an empty list.
    {
        choi::largest_detail::Best best;
        best.offer("D", choi::RealRoot(choi::Rational(1)),
                   [] { return std::array<std::pair<choi::RealRoot, choi::RealRoot>, 4>{}; }, [] { return false; });
        check(best.all().count("D") == 0, "issue #59: an all-rejected type has an entry in the per-type results");
        // On lattice 26 the per-type API reports every type with a nonempty, valid answer.
        const prs::SimplePolygon P(std::vector<prs::Point>{{5, 1}, {2, 2}, {0, 1}, {0, 3}, {-3, 4}, {-4, 1}, {-2, -1}, {0, -2}, {1, -4}, {3, -2}, {3, 0}});
        std::map<std::string, std::vector<choi::Rectangle>> all;
        std::map<std::string, choi::Rectangle> one;
        if (no_throw([&] { all = choi::largest_rectangles_by_type_all(P); one = choi::largest_rectangles_by_type(P); }, "issue #59 lattice 26")) {
            bool nonempty = true;
            for (const auto& [type, list] : all) nonempty = nonempty && !list.empty();
            check(nonempty && all.size() == one.size(), "issue #59: lattice 26's per-type results have an empty list");
            if (const auto it = one.find("D"); it != one.end())
                check(it->second.area.approx() < 18.6 - 1e-9, "issue #59: lattice 26 reports D's rectangle outside P");
        } else
            check(false, "issue #59: lattice 26 throws");
    }
    // Issue #83: double flush-edge B3 optimum ([1, 10] x [1, 10], exact area 81) where both the
    // top edge (3, 10)-(7, 10) and the right edge (10, 3)-(10, 7) are flush at theta = 0, so
    // theta = 0 is an endpoint of I for all four top/right contacts while corner_contained(v, 0)
    // is true. TypeB3::end_of_I must check that endpoint directly (in both general position and
    // collinear polygons).
    {
        const prs::SimplePolygon P(std::vector<prs::Point>{
            {Q(-1), Q(3)}, {Q(3), Q(-1)}, {Q(105, 10), Q(-1, 2)}, {Q(107, 10), Q(25, 10)},
            {Q(10), Q(3)}, {Q(10), Q(7)}, {Q(108, 10), Q(75, 10)}, {Q(105, 10), Q(106, 10)},
            {Q(75, 10), Q(107, 10)}, {Q(7), Q(10)}, {Q(3), Q(10)}, {Q(25, 10), Q(108, 10)},
            {Q(4, 10), Q(105, 10)},
        });
        check(!choi::collinear_triple(P).has_value(), "issue #83 B3 double-flush: expected general position");
        std::vector<choi::Rectangle> full, fast1, fast2;
        if (no_throw(
                [&] {
                    full = choi::largest_rectangles(P);
                    fast1 = choi::largest_all(P, nullptr, 1);
                    fast2 = choi::largest_all(P, nullptr, 2);
                },
                "issue #83 B3 double-flush")) {
            const RealRoot target(Q(81));
            check(full.size() == 1 && full[0].type == "B3" && full[0].area == target,
                  "issue #83: unpruned solver missed the B3 double flush-edge optimum of area 81");
            check(fast1.size() == 1 && fast1[0].type == "B3" && fast1[0].area == target,
                  "issue #83: pruned 1-thread largest_all missed the B3 double flush-edge optimum of area 81");
            check(fast2.size() == 1 && fast2[0].type == "B3" && fast2[0].area == target,
                  "issue #83: pruned 2-thread largest_all missed the B3 double flush-edge optimum of area 81");
        } else {
            check(false, "issue #83: B3 double-flush throws");
        }
    }
    // Issue #127: F1 rectangles with a corner pinned at a vertex of el or e2 (reading F12). In
    // this convex heptagon the largest rectangle has a side along the edge from (11, -12) to
    // (18, 12) and the opposite corner at the vertex (-5, 18). Its corners are rational and in
    // the closed polygon, so its area 361152/625 = 577.8432 bounds the optimum from below.
    // Both solvers returned 538.8966 (type F) before F12. The mirror image swaps the corner
    // roles. An independent numerical reference (a concave program at each orientation,
    // maximised over the orientation) also gives 577.8432.
    {
        using Q = Rational;
        const std::vector<prs::Point> ring{{-18, 6}, {-11, -12}, {1, -13}, {11, -12}, {18, 12}, {19, 17}, {-5, 18}};
        const std::vector<prs::Point> witness{
            {11, -12}, {Q(111310, 6250), Q(70920, 6250)}, {-5, 18}, {Q(-73810, 6250), Q(-33420, 6250)}};
        const Q witness_area(361152, 625);
        // The witness: a rectangle of that area in the closed polygon (convex: corners suffice).
        bool in = true;
        for (size_t i = 0; i < ring.size(); ++i) {
            const prs::Point &a = ring[i], &b = ring[(i + 1) % ring.size()];
            for (const auto& p : witness) in = in && (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x) >= 0;
        }
        const Q ux = witness[1].x - witness[0].x, uy = witness[1].y - witness[0].y;
        const Q vx = witness[3].x - witness[0].x, vy = witness[3].y - witness[0].y;
        const bool rect = ux * vx + uy * vy == 0 && witness[0].x + witness[2].x == witness[1].x + witness[3].x &&
                          witness[0].y + witness[2].y == witness[1].y + witness[3].y;
        check(in && rect && ux * vy - uy * vx == witness_area,
              "issue #127: the witness is not a rectangle of area 361152/625 in P");
        for (bool mirrored : {false, true}) {
            std::vector<prs::Point> pts;
            for (const auto& p : ring) pts.emplace_back(mirrored ? Q(-p.x) : Q(p.x), p.y);
            const prs::SimplePolygon P(pts);
            const std::string what = std::string("issue #127") + (mirrored ? " (mirrored)" : "");
            std::optional<choi::Rectangle> full, fast1, fast2;
            if (no_throw(
                    [&] {
                        full = choi::largest_rectangle_full(P);
                        fast1 = choi::largest(P, nullptr, 1);
                        fast2 = choi::largest(P, nullptr, 2);
                    },
                    what)) {
                const RealRoot target(witness_area);
                check(full && full->area == target, what + ": the full solver misses the area-361152/625 rectangle");
                check(fast1 && fast1->area == target, what + ": pruned 1-thread largest misses the area-361152/625 rectangle");
                check(fast2 && fast2->area == target, what + ": pruned 2-thread largest misses the area-361152/625 rectangle");
            } else {
                check(false, what + " throws");
            }
        }
    }
    // Issue #165: Infinitesimal kept N/D unreduced, so their degrees and coefficients
    // multiplied at every sum of values with different denominators. On this traced outline
    // (R11-traced-outline32, coordinates snapped to 1e-4, so 15-digit rationals), the right
    // staircase of the mirror image's top vertices 14 and 27, built just after the start of
    // the rotation, took about 20 s each (the case timed out in the v0.2.0 release); in lowest
    // terms it takes milliseconds. It must equal the staircase at a rational just after t*.
    {
        const std::vector<std::pair<double, double>> xy{
            {26.16, 0.0}, {26.0853, 3.0267}, {23.2253, 5.6118}, {19.0408, 7.4215}, {15.4826, 9.0315},
            {12.4086, 10.8329}, {8.7092, 12.2651}, {4.417, 12.9533}, {0.0, 13.524}, {-4.8852, 14.3265},
            {-10.2366, 14.4161}, {-14.7625, 12.888}, {-17.6426, 10.2915}, {-19.7415, 7.6947}, {-21.6979, 5.2428},
            {-22.5623, 2.618}, {-21.84, 0.0}, {-20.9924, -2.4358}, {-21.1209, -5.1033}, {-20.8698, -8.1344},
            {-18.4586, -10.7675}, {-14.2588, -12.4482}, {-9.6596, -13.6035}, {-4.9473, -14.5086}, {-0.0, -14.476},
            {4.4791, -13.1355}, {8.1322, -11.4525}, {11.9048, -10.3932}, {16.2986, -9.5075}, {20.169, -7.8613},
            {22.6483, -5.4724}, {24.5154, -2.8446}};
        std::vector<prs::Point> pts;
        for (const auto& [x, y] : xy) pts.emplace_back(prs::exact(x), prs::exact(y));
        const prs::SimplePolygon P(pts);
        const choi::Mirror Mi(P);
        const prs::SimplePolygon& Q2 = Mi.polygon();
        const choi::EventMap M(Q2, 1, choi::collinear_triple(P).has_value(), nullptr);
        for (const int u : {14, 27}) {
            const auto I = choi::DoubleStaircase::tangent_range(Q2, u);
            check(I.has_value(), "issue #165: traced outline top vertex " + std::to_string(u) + " has a tangent range");
            if (!I) continue;
            const choi::Angle s2(I->first.q + 1, I->first.t);  // the right staircase's start
            const Q t = s2.t.rational_value();
            const auto inf = choi::staircase(Q2, M.V(u), u, s2.quadrant(), choi::Infinitesimal::after(t));
            const auto rat = choi::staircase(Q2, M.V(u), u, s2.quadrant(), Q(t + Q(1, mpz_class(1) << 60)));
            bool same = inf.left_edge == rat.left_edge && inf.down_edge == rat.down_edge && inf.steps.size() == rat.steps.size();
            for (size_t i = 0; same && i < inf.steps.size(); ++i)
                same = inf.steps[i].a == rat.steps[i].a && inf.steps[i].b == rat.steps[i].b;
            check(same, "issue #165: traced outline staircase just after t* at top vertex " + std::to_string(u));
            const choi::DoubleStaircase ds(M, u);  // the double staircase built on it
            check(ds.start() == I->first, "issue #165: traced outline double staircase at top vertex " + std::to_string(u));
        }
    }
    // Review 4: the angle of a rectangle far from the origin.
    {
        choi::Rectangle r;
        const Q big("1000000000000000000000");
        r.corners = {{{RealRoot(big), RealRoot(big)}, {RealRoot(big + 1), RealRoot(big + Q(1, 1000))},
                      {RealRoot(big + 1), RealRoot(big + 2)}, {RealRoot(big), RealRoot(big + 2)}}};
        check(std::abs(r.angle() - std::atan(1.0 / 1000)) < 1e-12, "review 4: Rectangle::angle loses a translated direction");
        // Review 4 follow-up: at 2^1100 and 2^-1200 the components overflow and underflow doubles.
        for (const Q sc : std::vector<Q>{Q(mpz_class(1) << 1100), Q(Q(1) / Q(mpz_class(1) << 1200))}) {
            choi::Rectangle z;
            z.corners = {{{RealRoot(Q(0)), RealRoot(Q(0))}, {RealRoot(Q(4 * sc)), RealRoot(Q(3 * sc))},
                          {RealRoot(Q(sc)), RealRoot(Q(7 * sc))}, {RealRoot(Q(-3 * sc)), RealRoot(Q(4 * sc))}}};
            check(std::abs(z.angle() - std::atan(0.75)) < 1e-12, "review 4 follow-up: Rectangle::angle at an extreme scale");
        }
    }
    // Codex review of #200: a reach mask of the wrong length is refused, not read out of bounds.
    {
        const std::vector<prs::Point> ring{{0, 0}, {4, 0}, {4, 4}, {2, 1}, {0, 4}};  // vertex 3 reflex
        const prs::SimplePolygon P(ring);
        const std::vector<char> empty;
        auto refused = [](auto f) {
            try {
                f();
            } catch (const std::invalid_argument&) {
                return true;
            }
            return false;
        };
        check(refused([&] { (void)choi::EventMap(P, 1, std::nullopt, nullptr, &empty); }), "EventMap takes a short l_tops");
        const choi::EventMap M(P);
        check(refused([&] { (void)choi::TypeB3(M, 3, false, nullptr, nullptr, &empty); }), "TypeB3 takes a short reached_v");
        check(refused([&] { (void)choi::TypeB3(M, 3, false, nullptr, nullptr, nullptr, &empty); }),
              "TypeB3 takes a short reached_e");
        const choi::TypeB3::Top top(M, 3);
        check(refused([&] { (void)choi::TypeB3(M, 3, 0, top, &empty); }), "TypeB3 (u, v) takes a short reached_e");
        const prs::RayShooter R(ring);
        choi::TypeF F(R);
        check(refused([&] { F.skip_edges(std::vector<char>(2, 1)); }), "TypeF::skip_edges takes a short mask");
        check(!refused([&] { F.skip_edges({}); }), "TypeF::skip_edges refuses the empty (keep all) mask");
    }
    std::cout << "test_regressions: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
