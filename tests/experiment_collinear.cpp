// Issue #3, stages 0 and 2: the solvers on polygons with collinear vertices, with the general
// position check switched off (AllowCollinearScope). For each polygon it records whether the
// full solver (largest_rectangle) and the pruned one (largest) answer or throw, and compares
// the answer with the perturbation limit: the polygon with every vertex moved by eps in a
// random direction (general position), for eps = 1e-3, 1e-5 and 1e-7, three seeds each. The
// largest area is continuous in the vertices, so the exact answer must lie within the spread
// of the perturbed answers as eps shrinks.
//
//   experiment_collinear [generated polygons] [seed]
//
// Output: one line per polygon; a summary of the failures by message.
#include "choi/general_position.hpp"
#include "choi/largest.hpp"
#include "polygons.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <random>
#include <string>

using choi::Rational;
using prs::Point;

// Rectilinear "histogram" outlines on an integer grid: columns of random heights, so many
// corners share a horizontal or vertical line.
static std::vector<Point> histogram(std::mt19937_64& g, int columns) {
    std::uniform_int_distribution<int> h(1, 6), w(1, 3);
    std::vector<Point> top;
    int x = 0, last = -1;
    for (int i = 0; i < columns; ++i) {
        int y = h(g);
        while (y == last) y = h(g);
        last = y;
        const int x1 = x + w(g);
        top.emplace_back(x, y);
        top.emplace_back(x1, y);
        x = x1;
    }
    std::vector<Point> ring{Point(0, 0), Point(x, 0)};
    for (auto it = top.rbegin(); it != top.rend(); ++it) ring.push_back(*it);
    return ring;  // counterclockwise: along the base, then back over the tops
}

// A rectangle with rectangular notches cut into its sides, on a grid: corners line up.
static std::vector<Point> notched_grid(std::mt19937_64& g) {
    std::uniform_int_distribution<int> d(1, 3);
    const int W = 12, H = 8, a = d(g), b = d(g), c = d(g);
    return {{0, 0}, {3, 0}, {3, a}, {5, a}, {5, 0}, {7, 0}, {7, b}, {9, b}, {9, 0}, {W, 0},
            {W, H}, {8, H}, {8, H - c}, {4, H - c}, {4, H}, {0, H}};
}

static std::vector<Point> perturbed(const std::vector<Point>& ring, double eps, unsigned seed) {
    std::mt19937_64 g(seed);
    std::uniform_real_distribution<double> a(0, 2 * 3.14159265358979);
    std::vector<Point> out;
    for (const auto& p : ring) {
        const double t = a(g);
        out.emplace_back(Rational(p.x + Rational(eps * std::cos(t))), Rational(p.y + Rational(eps * std::sin(t))));
    }
    return out;
}

int main(int argc, char** argv) {
    const int generated = argc > 1 ? std::atoi(argv[1]) : 8;
    const unsigned seed = argc > 2 ? static_cast<unsigned>(std::atoi(argv[2])) : 1;
    std::vector<std::pair<std::string, std::vector<Point>>> corpus{
        {"G3-01-rebate-collinear (ProjectMIR 218.44)",
         {{0.0, 0.0}, {25.4, 0.0}, {25.4, 10.7}, {16.9, 10.7}, {16.9, 8.6}, {11.3, 8.6}, {11.3, 10.7}, {0.0, 10.7}}},
        {"G3-02-setbacks-same-line (ProjectMIR 240)",
         {{0.0, 0.0}, {30.0, 0.0}, {30.0, 8.0}, {24.0, 8.0}, {24.0, 11.0}, {6.0, 11.0}, {6.0, 8.0}, {0.0, 8.0}}},
    };
    std::mt19937_64 g(seed);
    for (int i = 0; i < generated; ++i) {
        if (i % 3 == 0) corpus.push_back({"histogram " + std::to_string(i), histogram(g, 3 + i % 3)});
        else if (i % 3 == 1) corpus.push_back({"notched grid " + std::to_string(i), notched_grid(g)});
        else {  // lattice polygons (pedestrian-ray-shooting's generator): shared grid lines both ways
            std::vector<Point> r;
            for (const auto& [x, y] : prs_test::lattice(6 + i % 10, static_cast<unsigned>(seed * 1000 + i), 3 + i % 4)) r.emplace_back(x, y);
            corpus.push_back({"lattice " + std::to_string(i), r});
        }
    }
    std::map<std::string, int> failures;
    int answered = 0, consistent = 0;
    for (const auto& [name, ring0] : corpus) {
        const auto ring = choi::without_straight_angles(ring0);
        std::optional<prs::SimplePolygon> P;
        try {
            P.emplace(ring);
        } catch (const std::exception& e) {
            std::cout << name << ": not a simple polygon (" << e.what() << ")\n";
            continue;
        }
        // The perturbation limit.
        double lo = 1e300, hi = -1e300;
        for (double eps : {1e-3, 1e-5, 1e-7})
            for (unsigned s = 1; s <= 3; ++s) {
                try {
                    const prs::SimplePolygon Q(perturbed(ring, eps, s));
                    choi::require_general_position(Q);
                    const auto r = choi::largest(Q, nullptr, 4);
                    if (r && eps < 1e-4) lo = std::min(lo, r->area.approx()), hi = std::max(hi, r->area.approx());
                } catch (const std::exception&) {
                }
            }
        std::string full, fast;
        double area = -1;
        {
            const choi::AllowCollinearScope allow;
            try {
                const auto r = choi::largest_rectangle_full(*P);
                area = r ? r->area.approx() : 0;
                full = r ? std::to_string(area) + " " + r->type : "none";
            } catch (const std::exception& e) {
                full = std::string("THROWS ") + e.what();
                ++failures[e.what()];
            }
            try {
                const auto r = choi::largest(*P, nullptr, 4);
                fast = r ? std::to_string(r->area.approx()) + " " + r->type : "none";
            } catch (const std::exception& e) {
                fast = std::string("THROWS ") + e.what();
                ++failures[e.what()];
            }
        }
        const bool ok = area >= 0 && lo <= hi && std::abs(area - lo) <= 1e-4 * std::max(1.0, area) &&
                        std::abs(area - hi) <= 1e-4 * std::max(1.0, area);
        answered += area >= 0;
        consistent += ok;
        std::cout << name << " (n " << P->size() << "): full " << full << "; pruned " << fast << "; perturbed [" << lo << ", "
                  << hi << "]" << (area >= 0 ? (ok ? " consistent" : " INCONSISTENT") : "") << std::endl;
        if (area >= 0 && !ok) {
            std::cout << "  ring:";
            for (const auto& p : ring) std::cout << " (" << p.x << ", " << p.y << ")";
            std::cout << std::endl;
        }
    }
    std::cout << "experiment_collinear: " << corpus.size() << " polygons, " << answered << " answered, " << consistent
              << " consistent with the perturbation limit\n";
    for (const auto& [what, k] : failures) std::cout << "  " << k << " x " << what << "\n";
}
