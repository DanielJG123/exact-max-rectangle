// Type A (journal Section 3, Lemma 5) against brute force.
//
// The brute force takes every pair of convex vertices (no visibility pruning, no ray
// shooting) and tests the square on their diagonal for containment directly: the closed
// square lies in the closed polygon exactly when no polygon edge meets its open interior
// and its centre is inside P (P has no holes). The set of squares found by type_a() must
// equal the brute-force set, and so must the largest area.
#include "choi/type_a.hpp"
#include "polygons.hpp"

#include <iostream>
#include <set>

using choi::Rational;

static long failures = 0, checks = 0;
static bool check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 20) std::cerr << "FAILED: " << what << "\n";
    return ok;
}

// Segment ab meets the open unit square (0,1)^2: some s in [0,1] with every coordinate
// strictly inside.
static bool meets_open_unit_square(const Rational ax, const Rational ay, const Rational bx, const Rational by) {
    Rational lo = 0, hi = 1;
    bool lo_open = false, hi_open = false;
    auto clip = [&](const Rational& p0, const Rational& d, const Rational& lim, bool upper) {
        if (d == 0) return upper ? p0 < lim : p0 > lim;
        const Rational s = (lim - p0) / d;
        if (upper == (d > 0)) {
            if (s < hi || (s == hi && !hi_open)) hi = s, hi_open = true;
        } else {
            if (s > lo || (s == lo && !lo_open)) lo = s, lo_open = true;
        }
        return true;
    };
    const Rational dx = bx - ax, dy = by - ay;
    if (!clip(ax, dx, 0, false) || !clip(ax, dx, 1, true) || !clip(ay, dy, 0, false) || !clip(ay, dy, 1, true))
        return false;
    return lo < hi || (lo == hi && !lo_open && !hi_open);
}

static bool square_in_polygon(const prs::SimplePolygon& P, const std::array<prs::Point, 4>& c) {
    // Square coordinates: origin c[0], axes c[1] - c[0] and c[3] - c[0] (orthogonal, equal).
    const Rational e1x = c[1].x - c[0].x, e1y = c[1].y - c[0].y, e2x = c[3].x - c[0].x, e2y = c[3].y - c[0].y;
    const Rational L2 = e1x * e1x + e1y * e1y;
    auto to_sq = [&](const prs::Point& p) {
        const Rational px = p.x - c[0].x, py = p.y - c[0].y;
        return std::make_pair(Rational((px * e1x + py * e1y) / L2), Rational((px * e2x + py * e2y) / L2));
    };
    const int n = P.size();
    for (int i = 0; i < n; ++i) {
        const auto a = to_sq(P.vertex(i)), b = to_sq(P.vertex(P.next(i)));
        if (meets_open_unit_square(a.first, a.second, b.first, b.second)) return false;
    }
    const Rational cx = (c[0].x + c[2].x) / 2, cy = (c[0].y + c[2].y) / 2;
    bool inside = false;  // crossing number; the centre is not on the boundary here
    for (int i = 0; i < n; ++i) {
        const auto& a = P.vertex(i);
        const auto& b = P.vertex(P.next(i));
        if ((a.y > cy) != (b.y > cy) && a.x + (cy - a.y) * (b.x - a.x) / (b.y - a.y) > cx) inside = !inside;
    }
    return inside;
}

int main(int argc, char** argv) {
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 60;
    long found = 0, pairs = 0, queries = 0, with_square = 0;
    for (int s = 0; s < polygons; ++s) {
        // Nearly circular stars: the square on any chord of a circle has its other two
        // corners on the circle, so with radii in [0.9, 1] many squares are just inside
        // or just outside. Then nearly convex and spiky stars, combs and spirals.
        const auto ring = s % 5 == 0   ? prs_test::star(12 + s % 13, 300 + s, 0.9)
                          : s % 5 == 1 ? prs_test::star(8 + s % 9, 300 + s, 0.85)
                          : s % 5 == 2 ? prs_test::star(10 + s % 11, 300 + s, 0.05)
                          : s % 5 == 3 ? prs_test::comb(1 + s % 3, 300 + s)
                                       : prs_test::spiral(3 + s % 4, 300 + s);
        const std::string name = "polygon " + std::to_string(s);
        const prs::RayShooter R(ring);
        const prs::SimplePolygon& P = R.polygon();
        choi::TypeAResult A;
        try {
            A = choi::type_a(R);
        } catch (const std::exception& e) {
            check(false, name + ": " + e.what());
            continue;
        }
        pairs += A.pairs;
        queries += A.queries;
        std::set<std::pair<int, int>> got, want;
        for (const auto& sq : A.squares) {
            got.insert({sq.v, sq.w});
            check(sq.area * 2 == (sq.corner[2].x - sq.corner[0].x) * (sq.corner[2].x - sq.corner[0].x) +
                                     (sq.corner[2].y - sq.corner[0].y) * (sq.corner[2].y - sq.corner[0].y),
                  name + ": area is half the squared diagonal");
        }
        std::optional<Rational> best;
        for (int v = 0; v < P.size(); ++v)
            for (int w = v + 1; w < P.size(); ++w) {
                if (P.is_reflex(v) || P.is_reflex(w)) continue;
                const auto c = choi::square_on_diagonal(P.vertex(v), P.vertex(w));
                if (!square_in_polygon(P, c)) continue;
                want.insert({v, w});
                const Rational a = ((P.vertex(w).x - P.vertex(v).x) * (P.vertex(w).x - P.vertex(v).x) +
                                    (P.vertex(w).y - P.vertex(v).y) * (P.vertex(w).y - P.vertex(v).y)) /
                                   2;
                if (!best || a > *best) best = a;
            }
        found += static_cast<long>(want.size());
        with_square += !want.empty();
        if (!check(got == want, name + ": squares differ (found " + std::to_string(got.size()) + ", brute force " +
                                    std::to_string(want.size()) + ")"))
            continue;
        check(A.best == best, name + ": largest area differs");
    }
    {  // By hand: in the unit square both diagonals give the polygon itself (area 1).
        const prs::RayShooter R({{0, 0}, {1, 0}, {1, 1}, {0, 1}});
        const auto A = choi::type_a(R);
        std::set<std::pair<int, int>> got;
        for (const auto& sq : A.squares) got.insert({sq.v, sq.w});
        check(got == std::set<std::pair<int, int>>{{0, 2}, {1, 3}} && A.best == Rational(1),
              "unit square: the two diagonal squares, area 1");
    }
    std::cout << "polygons " << polygons << " (" << with_square << " with a type-A square), squares " << found
              << ", convex visible pairs " << pairs << ", ray-shooting queries " << queries << "\n";
    std::cout << "test_type_a: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
