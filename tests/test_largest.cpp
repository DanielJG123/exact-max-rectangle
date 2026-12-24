// The public result (largest.hpp): for each type's largest rectangle, the corners are checked
// independently of the solvers, in floating point:
// - they form a rectangle (perpendicular, equal opposite sides), counterclockwise;
// - its area is the reported exact area;
// - it lies in P: its centre is inside P, and no edge of P meets the rectangle shrunk by a
//   small margin (contacts lie on its boundary).
// This checks the corner computation, including the mapping back from the mirror pass. The
// containment itself is decided exactly by the solvers; this is a second, approximate check.
// Also, the pruned solver on 4 threads, largest(P, nullptr, 4), must return exactly the
// rectangle largest_rectangle_full(P) returns (type, area, corners): the full solver (issue #53).
//
//   test_largest [polygons, default 2]      generated polygons
//   test_largest <rings file>               the polygons of a rings file ("POLYGON <name>",
//                                           "RING x0 y0 ..."), e.g. from tools/benchmark.py
#include "choi/largest.hpp"
#include "notched_ring.hpp"
#include "polygons.hpp"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>

static long failures = 0, checks = 0;
static bool check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 30) std::cerr << "FAILED: " << what << "\n";
    return ok;
}

struct V2 {
    double x, y;
};
static V2 sub(V2 a, V2 b) { return {a.x - b.x, a.y - b.y}; }
static double dot(V2 a, V2 b) { return a.x * b.x + a.y * b.y; }
static double cross(V2 a, V2 b) { return a.x * b.y - a.y * b.x; }

static bool inside(const std::vector<V2>& P, V2 p) {  // even-odd rule
    bool in = false;
    for (size_t i = 0, j = P.size() - 1; i < P.size(); j = i++)
        if ((P[i].y > p.y) != (P[j].y > p.y) && p.x < (P[j].x - P[i].x) * (p.y - P[i].y) / (P[j].y - P[i].y) + P[i].x) in = !in;
    return in;
}

// Does the segment ab meet the open box (0, w) x (0, h)? (Liang-Barsky clipping.)
static bool meets_box(V2 a, V2 b, double w, double h) {
    double lo = 0, hi = 1;
    const double d[2] = {b.x - a.x, b.y - a.y}, p0[2] = {a.x, a.y}, lim[2] = {w, h};
    for (int k = 0; k < 2; ++k) {
        if (d[k] == 0) {
            if (p0[k] <= 0 || p0[k] >= lim[k]) return false;
            continue;
        }
        double t0 = (0 - p0[k]) / d[k], t1 = (lim[k] - p0[k]) / d[k];
        if (t0 > t1) std::swap(t0, t1);
        lo = std::max(lo, t0);
        hi = std::min(hi, t1);
    }
    return lo < hi;
}

static void check_polygon(const std::string& name, const prs_test::Ring& ring) {
    const prs::SimplePolygon P(ring);
    std::vector<V2> poly;
    for (const auto& [x, y] : ring) poly.push_back({x, y});
    double scale = 0;
    for (const auto& p : poly) scale = std::max({scale, std::abs(p.x), std::abs(p.y)});
    const auto best = choi::largest_rectangles_by_type(P);
    check(!best.empty(), name + ": no rectangle");
    const auto overall = choi::largest_rectangle_full(P);
    check(overall.has_value(), name + ": no largest rectangle");
    for (const auto& [type, r] : best) {
        const std::string where = name + " " + type;
        if (overall) check(!(r.area > overall->area), where + ": larger than the largest");
        V2 c[4];
        for (int i = 0; i < 4; ++i) c[i] = {r.corners[i].first.approx(), r.corners[i].second.approx()};
        const V2 e0 = sub(c[1], c[0]), e1 = sub(c[2], c[1]), e2 = sub(c[3], c[2]), e3 = sub(c[0], c[3]);
        const double w = std::sqrt(dot(e0, e0)), h = std::sqrt(dot(e1, e1));
        const double tol = 1e-9 * std::max(1.0, scale);
        check(std::abs(dot(e0, e1)) <= tol * (w + h) && std::abs(dot(e1, e2)) <= tol * (w + h), where + ": sides not perpendicular");
        check(std::abs(std::sqrt(dot(e2, e2)) - w) <= tol && std::abs(std::sqrt(dot(e3, e3)) - h) <= tol, where + ": opposite sides differ");
        check(cross(e0, e1) > 0, where + ": corners not counterclockwise");
        check(std::abs(w * h - r.area.approx()) <= 1e-9 * std::max(1.0, r.area.approx()), where + ": area is not the corners'");
        // In the rectangle's own axes: origin c[0], x along e0, y along e1.
        const V2 ux{e0.x / w, e0.y / w}, uy{e1.x / h, e1.y / h};
        auto local = [&](V2 p) {
            const V2 d = sub(p, c[0]);
            return V2{dot(d, ux), dot(d, uy)};
        };
        const V2 centre{(c[0].x + c[2].x) / 2, (c[0].y + c[2].y) / 2};
        check(inside(poly, centre), where + ": centre outside P");
        const double m = 1e-7 * std::max(1.0, scale);
        bool clear = true;
        for (size_t i = 0; i < poly.size(); ++i) {
            V2 a = local(poly[i]), b = local(poly[(i + 1) % poly.size()]);
            a = {a.x - m, a.y - m};
            b = {b.x - m, b.y - m};
            if (meets_box(a, b, w - 2 * m, h - 2 * m)) clear = false;
        }
        check(clear, where + ": an edge of P cuts the rectangle");
    }
    choi::LargestStats fast_stats;
    const auto fast = choi::largest(P, &fast_stats, 4);
    // Reported per call too (issue #155): the final gate rejects nothing in general position.
    check(fast_stats.invalid_candidates == 0, name + ": the final containment gate rejected a candidate");
    check(fast.has_value() == overall.has_value(), name + ": largest and largest_rectangle disagree on existence");
    if (fast && overall) {
        bool same = fast->type == overall->type && fast->area == overall->area;
        for (int i = 0; i < 4; ++i)
            same = same && fast->corners[i].first == overall->corners[i].first && fast->corners[i].second == overall->corners[i].second;
        check(same, name + ": largest (pruned, 4 threads) differs from largest_rectangle");
    }
    std::cout << name << ":";
    for (const auto& [type, r] : best) std::cout << " " << type << " " << r.area.approx();
    if (overall) std::cout << "; largest " << overall->type << " " << overall->area.approx() << " at angle " << overall->angle();
    std::cout << "\n";
}

// Issue #155: the final gate's test for Type A squares, in all four directions of the first
// side, inside and across the notch of an L-shaped polygon.
static void check_square_gate() {
    using choi::Rational;
    auto pt = [](Rational x, Rational y) { return prs::Point(x, y); };
    // L-shape: [0, 4] x [0, 4] without (2, 4] x (2, 4].
    const prs::SimplePolygon L(std::vector<prs::Point>{pt(0, 0), pt(4, 0), pt(4, 2), pt(2, 2), pt(2, 4), pt(0, 4)});
    // The square with diagonal (cx - h, cy - h) .. (cx + h, cy + h), corners listed from the
    // corner k (0..3) on, counterclockwise: the first side points in each of four directions.
    auto square = [&](Rational cx, Rational cy, Rational hx, Rational hy, int k) {
        // Corners counterclockwise: centre + (hx, hy) turned by 0, 90, 180, 270 degrees.
        std::array<prs::Point, 4> c = {pt(cx - hx, cy - hy), pt(cx + hy, cy - hx), pt(cx + hx, cy + hy), pt(cx - hy, cy + hx)};
        std::array<prs::Point, 4> r;
        for (int i = 0; i < 4; ++i) r[static_cast<size_t>(i)] = c[static_cast<size_t>((i + k) % 4)];
        return r;
    };
    for (int k = 0; k < 4; ++k) {
        const std::string where = "square gate, start " + std::to_string(k);
        // Axis-parallel and tilted squares in the lower-left arm.
        check(choi::largest_detail::square_in_polygon(L, square(1, 1, Rational(1, 2), Rational(1, 2), k)), where + ": inside");
        check(choi::largest_detail::square_in_polygon(L, square(1, 1, Rational(1, 2), Rational(1, 5), k)), where + ": tilted inside");
        check(choi::largest_detail::square_in_polygon(L, square(1, 1, 1, 1, k)), where + ": touching the boundary");
        // Across the notch (corner (3, 3) is outside), and outside altogether.
        check(!choi::largest_detail::square_in_polygon(L, square(2, 2, 1, 1, k)), where + ": across the notch");
        check(!choi::largest_detail::square_in_polygon(L, square(Rational(5, 2), Rational(5, 2), Rational(1, 4), Rational(1, 7), k)),
              where + ": in the notch");
        check(!choi::largest_detail::square_in_polygon(L, square(1, 1, Rational(3, 2), Rational(1, 3), k)), where + ": through a wall");
    }
}

int main(int argc, char** argv) {
    // Issue #102: cross-check every ArbFilterFT rejection in TypeF::feasible_by_rays against
    // exact FieldValue feasibility throughout the test_largest run.
    const choi::TypeF::ArbCrossCheckScope arb_cross_check;
    check_square_gate();
    if (argc > 1 && std::string(argv[1]).find_first_not_of("0123456789") != std::string::npos) {
        std::ifstream in(argv[1]);
        if (!in) {
            std::cerr << "cannot read " << argv[1] << "\n";
            return 2;
        }
        std::string line, name;
        long skipped = 0;
        while (std::getline(in, line)) {
            if (line.rfind("POLYGON ", 0) == 0) name = line.substr(8);
            if (line.rfind("RING", 0) != 0) continue;
            std::istringstream ss(line.substr(4));
            prs_test::Ring ring;
            double x, y;
            while (ss >> x >> y) ring.emplace_back(x, y);
            // Only input outside the library's scope (collinear vertices) is a skip; any other
            // exception is a failure (review 5).
            try {
                check_polygon(name, ring);
            } catch (const choi::GeneralPositionError& e) {
                ++skipped;
                std::cout << name << ": rejected (" << e.what() << ")\n";
            } catch (const std::exception& e) {
                ++failures;
                std::cout << name << ": FAILED with an exception (" << e.what() << ")\n";
            }
        }
        check(choi::largest_detail::invalid_candidates() == 0, "a candidate failed the exact containment check on input in general position (issue #3)");
        check(choi::TypeF::global_arb_filter_disagreements().load() == 0,
              "an ArbFilterFT rejection disagreed with exact feasibility (issue #102)");
        std::cout << "test_largest: " << checks << " checks, " << failures << " failures (" << skipped
                  << " polygons rejected, " << choi::TypeF::global_arb_filter_rejections().load()
                  << " Arb rejections cross-checked)\n";
        return failures == 0 ? 0 : 1;
    }
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 2;
    const int only_polygon = argc > 2 ? std::atoi(argv[2]) : -1;  // the suite runs one per entry
    if (only_polygon <= 0) {
        // Issue #101: convex_seed_area(P) is a valid exact lower bound <= largest(P)->area on
        // strictly convex polygons (including thin elongated shapes) and nullopt on non-convex ones.
        const prs_test::Ring octagon{{-2003, -1998}, {-1997, -2002}, {1995, -2006}, {2005, -1994},
                                     {2001, 1998},   {1999, 2002},   {-1993, 2006}, {-2007, 1994}};
        prs_test::Ring elongated = prs_test::convex(14, 603);
        for (auto& [x, y] : elongated) x *= 10.0;
        const std::vector<std::pair<std::string, prs_test::Ring>> seed_cases{
            {"review 4 octagon", octagon},
            {"convex(12, 601)", prs_test::convex(12, 601)},
            {"convex(20, 602)", prs_test::convex(20, 602)},
            {"elongated 10:1 convex(14, 603)", elongated},
        };
        const choi::RealRoot zero(choi::Rational(0));
        for (const auto& [sname, sring] : seed_cases) {
            const prs::SimplePolygon P(sring);
            const auto seed = choi::largest_detail::convex_seed_area(P);
            const auto best = choi::largest(P);
            check(seed.has_value() && *seed > zero, sname + ": convex_seed_area did not produce a positive lower bound");
            check(best.has_value(), sname + ": largest(P) returned no rectangle");
            if (seed && best) check(!(*seed > best->area), sname + ": convex_seed_area exceeds largest(P)->area");
        }
        const prs::SimplePolygon non_convex(choi_test::notched(1, 400));
        check(!choi::largest_detail::convex_seed_area(non_convex).has_value(),
              "convex_seed_area should return nullopt on non-convex polygons");
    }
    for (int s = 0; s < polygons; ++s) {
        if (only_polygon >= 0 && s != only_polygon) continue;
        switch (s % 4) {
            case 0: check_polygon("notched(1, " + std::to_string(400 + s) + ")", choi_test::notched(1, 400 + s)); break;
            case 1: check_polygon("star(12, " + std::to_string(400 + s) + ")", prs_test::star(12, 400 + s, 0.05)); break;
            case 2: check_polygon("comb(2, " + std::to_string(400 + s) + ")", prs_test::comb(2, 400 + s)); break;
            default: check_polygon("spiral(2, " + std::to_string(400 + s) + ")", prs_test::spiral(2, 400 + s)); break;
        }
    }
    check(choi::largest_detail::invalid_candidates() == 0, "a candidate failed the exact containment check on input in general position (issue #3)");
    check(choi::TypeF::global_arb_filter_disagreements().load() == 0,
          "an ArbFilterFT rejection disagreed with exact feasibility (issue #102)");
    std::cout << "test_largest: " << checks << " checks, " << failures << " failures ("
              << choi::TypeF::global_arb_filter_rejections().load() << " Arb rejections cross-checked)\n";
    return failures == 0 ? 0 : 1;
}
