// Coincident events (spec/03, A4 and decision D1(a)): every rotation either ends with the
// staircase equal to the definition between every two events, or is rejected with
// DegenerateInput. Nothing else: no wrong staircase, no internal error.
//
// The polygons are centrally symmetric (star-shaped around the origin, m points in the upper
// half and their negatives), so every pair alignment has a mirror pair aligned at the same
// orientation. No three vertices are collinear, yet independent events of one staircase
// coincide: a merge with a ray event, or a hinge passing exactly through a vertex.
#include "choi/maintained_staircase.hpp"

#include <cmath>
#include <iostream>
#include <random>
#include <tuple>

using namespace choi;

static std::vector<prs::Point> symmetric_star(int m, unsigned seed) {
    std::mt19937 g(seed);
    std::uniform_real_distribution<double> rad(0.3, 1.0);
    std::vector<prs::Point> half;
    for (int i = 0; i < m; ++i) {
        const double a = 3.14159265358979 * (i + 0.5) / m, r = (i % 2 ? 0.35 : 1.0) * rad(g);
        half.emplace_back(Rational(std::lround(1000 * r * std::cos(a))), Rational(std::lround(1000 * r * std::sin(a))));
    }
    auto ring = half;
    for (const auto& q : half) ring.emplace_back(Rational(-q.x), Rational(-q.y));
    return ring;
}

int main(int argc, char** argv) {
    const unsigned seeds = argc > 1 ? static_cast<unsigned>(std::atoi(argv[1])) : 24;
    long correct = 0, rejected = 0, wrong = 0, other = 0, polygons = 0;
    for (unsigned seed = 1; seed <= seeds; ++seed) {
        const prs::SimplePolygon P(symmetric_star(4 + static_cast<int>(seed % 3), seed));
        const EventMap M(P);
        ++polygons;
        for (int u = 0; u < P.size(); ++u) {
            if (!P.is_reflex(u)) continue;
            const std::string where = "seed " + std::to_string(seed) + " u " + std::to_string(u);
            try {
                MaintainedStaircase S(M, u);
                Angle prev = S.start();
                bool good = true;
                while (good) {
                    const auto nxt = S.peek();
                    const Angle until = nxt ? *nxt : S.end();
                    if (prev < until) {
                        const Angle th = angle_between(prev, until);
                        const auto R = staircase(P, u, th.quadrant(), th.t.rational_value());
                        std::vector<std::tuple<int, int, int>> a, b;
                        for (const auto& x : S.steps()) a.emplace_back(x.a, x.b, x.oblique);
                        for (const auto& x : R.steps) b.emplace_back(x.a, x.b, x.oblique);
                        if (a != b) {
                            good = false;
                            if (++wrong <= 10) std::cerr << "FAILED: " << where << ": wrong staircase at " << th.approx() << "\n";
                        }
                    }
                    if (!nxt) break;
                    prev = until;
                    while (S.peek() && *S.peek() == until) S.process_next();
                }
                correct += good;
            } catch (const prs::DegenerateInput&) {
                ++rejected;
            } catch (const std::exception& e) {
                if (++other <= 10) std::cerr << "FAILED: " << where << ": " << e.what() << "\n";
            }
        }
    }
    std::cout << "symmetric polygons " << polygons << ": rotations equal to the definition " << correct
              << ", rejected as degenerate " << rejected << "\n";
    std::cout << "test_coincident_events: " << wrong << " wrong staircases, " << other << " other errors\n";
    // The screen is only meaningful if both outcomes occur.
    if (correct == 0 || rejected == 0) {
        std::cerr << "FAILED: the corpus no longer exercises both outcomes\n";
        return 1;
    }
    return wrong + other == 0 ? 0 : 1;
}
