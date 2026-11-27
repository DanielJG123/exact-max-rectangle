// Step 4 groundwork: the staircase S_theta(u) through the whole rotation, by brute force.
//
// The candidate event angles (event_catalogue.hpp) are every pair alignment, every corner
// (x of one vertex, y of another) on the line of an edge, and every corner built from a
// foot of u's rays on the line of an edge.
// The test collects every such candidate angle in each quadrant, takes exact rational
// angles between consecutive candidates, and checks that the staircase's combinatorial
// structure (its steps: end vertices and oblique edge) is the same at two angles in each
// interval. Any change between candidates would be an event missing from the catalogue.
// The resulting sequence of staircases is the reference the maintained staircase
// (Lemmas 9-12) must reproduce.
#include "choi/algebraic.hpp"
#include "choi/staircase.hpp"
#include "event_catalogue.hpp"
#include "polygons.hpp"

#include <iostream>

using catalogue::signature;
using choi::Rational;
using choi::RealRoot;

static long failures = 0, checks = 0;
static void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 10) std::cerr << "FAILED: " << what << "\n";
}

int main() {
    long intervals = 0, events = 0, staircases = 0;
    for (int s = 0; s < 9; ++s) {
        const auto ring = s % 3 == 0 ? prs_test::star(7 + s % 6, s, 0.05)
                        : s % 3 == 1 ? prs_test::comb(1 + s % 2, s)
                                     : prs_test::spiral(2 + s % 3, s);
        const prs::SimplePolygon P(ring);
        const int n = P.size();
        for (int q = 0; q < 4; ++q) {
            const auto per_u = catalogue::candidates(P, q);
            for (int u = 0; u < n; ++u) events += static_cast<long>(per_u[u].size());
            for (int u = 0; u < n; ++u) {
                if (!P.is_reflex(u)) continue;
                const auto& c = per_u[u];
                // Two rational angles in each open interval between candidates (and past the last).
                for (size_t k = 0; k < c.size(); ++k) {
                    Rational lo, hi;
                    if (k + 1 < c.size()) {
                        const Rational mid = choi::rational_between(c[k], c[k + 1]);
                        lo = choi::rational_between(c[k], RealRoot(mid));
                        hi = choi::rational_between(RealRoot(mid), c[k + 1]);
                    } else {
                        lo = choi::rational_between(c[k], RealRoot(Rational(c[k].approx() + 2.0)));
                        hi = lo + 1;
                    }
                    ++intervals;
                    bool ok1 = true, ok2 = true;
                    choi::Staircase<Rational> S1, S2;
                    try {
                        S1 = choi::staircase(P, u, q, lo);
                    } catch (const prs::DegenerateInput&) {
                        ok1 = false;
                    }
                    try {
                        S2 = choi::staircase(P, u, q, hi);
                    } catch (const prs::DegenerateInput&) {
                        ok2 = false;
                    }
                    check(ok1 == ok2, "validity of the staircase changes inside an interval");
                    if (!ok1 || !ok2) continue;
                    ++staircases;
                    check(signature(S1) == signature(S2), "staircase changes between candidate events, polygon " +
                                                              std::to_string(s) + " q " + std::to_string(q) + " u " +
                                                              std::to_string(u));
                }
            }
        }
    }
    std::cout << "candidate events " << events << ", intervals " << intervals << ", staircase pairs " << staircases
              << "\n";
    std::cout << "test_event_catalogue: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
