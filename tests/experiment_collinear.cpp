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
#include "choi/maintained_staircase.hpp"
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

// The staircase layer on collinear input: for every reflex u, the maintained staircase must
// equal the one built exactly at a rational orientation inside every gap between its events.
// Returns (gaps checked, gaps wrong); a rotation that throws counts as one wrong gap.
static std::pair<long, long> check_staircases(const prs::SimplePolygon& P) {
    const choi::EventMap M(P);
    long checked = 0, wrong = 0;
    for (int u = 0; u < P.size(); ++u) {
        if (!P.is_reflex(u)) continue;
        try {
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
                        ++checked;
                        wrong += !same;
                    }
                }
                if (!nx) break;
                prev = until;
                while (S.peek() && *S.peek() == until) S.process_next();
            }
        } catch (const std::exception&) {
            ++wrong;
        }
    }
    return {checked, wrong};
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
    int tested = 0, consistent = 0, answered_full = 0, answered_fast = 0, agree_full = 0, agree_fast = 0, solvers_equal = 0;
    long staircase_gaps = 0, staircase_wrong = 0;
    for (const auto& [name, ring0] : corpus) {
        const auto ring = choi::without_straight_angles(ring0);
        std::optional<prs::SimplePolygon> P;
        try {
            P.emplace(ring);
        } catch (const std::exception& e) {
            std::cout << name << ": not a simple polygon (" << e.what() << ")\n";
            continue;
        }
        ++tested;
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
        // Each solver separately (issue #60): its answer, and its agreement with the limit. Both
        // must answer, agree with the limit, and agree with each other exactly.
        struct Outcome {
            std::string text;
            std::optional<choi::RealRoot> area;
            bool answered = false;
        };
        auto run = [&](auto solve) {
            Outcome o;
            const choi::AllowCollinearScope allow;
            try {
                const auto r = solve();
                if (r) {
                    o.area = r->area;
                    o.answered = true;
                    o.text = std::to_string(r->area.approx()) + " " + r->type;
                } else {
                    o.text = "NO RECTANGLE";
                }
            } catch (const std::exception& e) {
                o.text = std::string("THROWS ") + e.what();
                ++failures[e.what()];
            }
            return o;
        };
        const Outcome full = run([&] { return choi::largest_rectangle(*P); });
        const Outcome fast = run([&] { return choi::largest(*P, nullptr, 4); });
        auto agrees = [&](const Outcome& o) {
            if (!o.answered || !(lo <= hi)) return false;
            const double a = o.area->approx();
            return std::abs(a - lo) <= 1e-4 * std::max(1.0, a) && std::abs(a - hi) <= 1e-4 * std::max(1.0, a);
        };
        const auto [gaps, bad_gaps] = check_staircases(*P);
        staircase_gaps += gaps;
        staircase_wrong += bad_gaps;
        const bool same = full.answered && fast.answered && *full.area == *fast.area;
        const bool ok = agrees(full) && agrees(fast) && same;
        answered_full += full.answered;
        answered_fast += fast.answered;
        agree_full += agrees(full);
        agree_fast += agrees(fast);
        solvers_equal += same;
        consistent += ok;
        const double area = full.answered ? full.area->approx() : -1;
        std::cout << name << " (n " << P->size() << "): full " << full.text << "; pruned " << fast.text << "; perturbed [" << lo << ", "
                  << hi << "]" << (ok ? " consistent" : " INCONSISTENT") << (full.answered && fast.answered && !same ? " (solvers differ)" : "")
                  << "; staircases " << gaps - bad_gaps << "/" << gaps << (bad_gaps ? " WRONG" : "") << std::endl;
        if (!ok) {
            std::cout << "  ring:";
            for (const auto& p : ring) std::cout << " (" << p.x << ", " << p.y << ")";
            std::cout << std::endl;
        }
    }
    std::cout << "experiment_collinear: " << tested << " polygons; full solver answered " << answered_full << ", agrees with the limit "
              << agree_full << "; pruned answered " << answered_fast << ", agrees " << agree_fast << "; equal exactly " << solvers_equal
              << "; consistent (both agree and are equal) " << consistent << "; staircase gaps " << staircase_gaps << ", wrong "
              << staircase_wrong << "\n";
    for (const auto& [what, k] : failures) std::cout << "  " << k << " x " << what << "\n";
    return consistent == tested && staircase_wrong == 0 ? 0 : 1;
}
