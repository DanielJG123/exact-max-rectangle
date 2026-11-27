// The public result (largest.hpp): for each type's largest rectangle, the corners are checked
// independently of the solvers, in floating point:
// - they form a rectangle (perpendicular, equal opposite sides), counterclockwise;
// - its area is the reported exact area;
// - it lies in P: its centre is inside P, and no edge of P meets the rectangle shrunk by a
//   small margin (contacts lie on its boundary).
// This checks the corner computation, including the mapping back from the mirror pass. The
// containment itself is decided exactly by the solvers; this is a second, approximate check.
#include "choi/largest.hpp"
#include "notched_ring.hpp"
#include "polygons.hpp"

#include <cmath>
#include <iostream>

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
    const auto overall = choi::largest_rectangle(P);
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
    std::cout << name << ":";
    for (const auto& [type, r] : best) std::cout << " " << type << " " << r.area.approx();
    if (overall) std::cout << "; largest " << overall->type << " " << overall->area.approx() << " at angle " << overall->angle();
    std::cout << "\n";
}

int main(int argc, char** argv) {
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 2;
    for (int s = 0; s < polygons; ++s) {
        switch (s % 4) {
            case 0: check_polygon("notched(1, " + std::to_string(400 + s) + ")", choi_test::notched(1, 400 + s)); break;
            case 1: check_polygon("star(12, " + std::to_string(400 + s) + ")", prs_test::star(12, 400 + s, 0.05)); break;
            case 2: check_polygon("comb(2, " + std::to_string(400 + s) + ")", prs_test::comb(2, 400 + s)); break;
            default: check_polygon("spiral(2, " + std::to_string(400 + s) + ")", prs_test::spiral(2, 400 + s)); break;
        }
    }
    std::cout << "test_largest: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
