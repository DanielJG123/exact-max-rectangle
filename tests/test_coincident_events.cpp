// Coincident events (spec/03, A4 and 3.6): several staircase events at one orientation are
// processed one by one, as the paper says, and the maintained staircase must still equal the
// definition between every two events. No rotation may be rejected, give a wrong staircase,
// or raise any other error.
//
// Two families, both with no three vertices collinear (the paper's general position):
// - centrally symmetric polygons (star-shaped around the origin, m points in the upper half
//   and their negatives): every pair alignment has a mirror pair at the same orientation, and
//   the hinge of u's single step passes exactly through -u;
// - orthogonal polygons (all angles right angles, rotated off the axes; every x and y used by
//   exactly two vertices): a step's hinge passes through a vertex wherever that vertex sees
//   the step's two ends at a right angle, and parallel edges turn horizontal together.
// The test also requires that coincident candidates actually occur.
#include "choi/maintained_staircase.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <set>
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

// x-monotone orthogonal polygon: a bottom profile below y = 0 and a top profile above it,
// with their own breakpoints (shared only at the two ends) and distinct depths and heights,
// rotated by the rational rotation (3/5, 4/5).
static std::vector<prs::Point> orthogonal(int kb, int kt, unsigned seed) {
    std::mt19937 g(seed);
    std::set<long> used;
    auto fresh = [&](long lo, long hi) {
        for (;;) {
            const long v = lo + static_cast<long>(g() % static_cast<unsigned>(hi - lo));
            if (used.insert(v).second) return v;
        }
    };
    const long x0 = 0, x1 = 1000;
    used.insert(x0);
    used.insert(x1);
    std::vector<long> xb{x0}, xt{x0};
    for (int i = 0; i + 1 < kb; ++i) xb.push_back(fresh(x0 + 1, x1));
    for (int i = 0; i + 1 < kt; ++i) xt.push_back(fresh(x0 + 1, x1));
    std::sort(xb.begin(), xb.end());
    std::sort(xt.begin(), xt.end());
    xb.push_back(x1);
    xt.push_back(x1);
    std::set<long> ys;
    auto fresh_y = [&](long lo, long hi) {
        for (;;) {
            const long v = lo + static_cast<long>(g() % static_cast<unsigned>(hi - lo));
            if (ys.insert(v).second) return v;
        }
    };
    std::vector<long> depth, height;
    for (int i = 0; i < kb; ++i) depth.push_back(-fresh_y(50, 1000));
    for (int i = 0; i < kt; ++i) height.push_back(fresh_y(50, 1000));
    std::vector<std::pair<long, long>> pts;  // counterclockwise
    for (int i = 0; i < kb; ++i) {
        pts.emplace_back(xb[static_cast<size_t>(i)], depth[static_cast<size_t>(i)]);
        pts.emplace_back(xb[static_cast<size_t>(i + 1)], depth[static_cast<size_t>(i)]);
    }
    for (int i = kt - 1; i >= 0; --i) {
        pts.emplace_back(xt[static_cast<size_t>(i + 1)], height[static_cast<size_t>(i)]);
        pts.emplace_back(xt[static_cast<size_t>(i)], height[static_cast<size_t>(i)]);
    }
    std::vector<prs::Point> ring;
    for (const auto& [x, y] : pts)
        ring.emplace_back(Rational(3 * x - 4 * y, 5), Rational(4 * x + 3 * y, 5));
    return ring;
}

struct Totals {
    long polygons = 0, skipped = 0, correct = 0, rejected = 0, wrong = 0, other = 0, coincident = 0;
};

static void screen(const std::string& family, const std::vector<prs::Point>& ring, Totals& T) {
    std::unique_ptr<prs::SimplePolygon> P;
    std::unique_ptr<EventMap> M;
    try {
        P = std::make_unique<prs::SimplePolygon>(ring);
        M = std::make_unique<EventMap>(*P);
    } catch (const prs::DegenerateInput&) {
        ++T.skipped;  // three collinear vertices: outside the paper's general position
        return;
    }
    ++T.polygons;
    for (int u = 0; u < P->size(); ++u) {
        if (!P->is_reflex(u)) continue;
        const std::string where = family + " u " + std::to_string(u);
        try {
            MaintainedStaircase S(*M, u);
            Angle prev = S.start();
            bool good = true;
            while (good) {
                const auto nxt = S.peek();
                const Angle until = nxt ? *nxt : S.end();
                if (prev < until) {
                    const Angle th = angle_between(prev, until);
                    const auto R = staircase(*P, u, th.quadrant(), th.t.rational_value());
                    std::vector<std::tuple<int, int, int>> a, b;
                    for (const auto& x : S.steps()) a.emplace_back(x.a, x.b, x.oblique);
                    for (const auto& x : R.steps) b.emplace_back(x.a, x.b, x.oblique);
                    if (a != b) {
                        good = false;
                        if (++T.wrong <= 10) std::cerr << "FAILED: " << where << ": wrong staircase at " << th.approx() << "\n";
                    }
                }
                if (!nxt) break;
                prev = until;
                while (S.peek() && *S.peek() == until) S.process_next();
            }
            T.correct += good;
            T.coincident += S.stats().coincident;
            if (S.stats().rebuilt != 0 && ++T.other <= 10)
                std::cerr << "FAILED: " << where << ": a rebuild at a degenerate ray event in general position (issue #3)\n";
        } catch (const prs::DegenerateInput& e) {
            if (++T.rejected <= 10) std::cerr << "FAILED: " << where << ": rejected: " << e.what() << "\n";
        } catch (const std::exception& e) {
            if (++T.other <= 10) std::cerr << "FAILED: " << where << ": " << e.what() << "\n";
        }
    }
}

int main(int argc, char** argv) {
    const unsigned seeds = argc > 1 ? static_cast<unsigned>(std::atoi(argv[1])) : 24;
    Totals sym, orth;
    for (unsigned seed = 1; seed <= seeds; ++seed) {
        screen("symmetric seed " + std::to_string(seed), symmetric_star(4 + static_cast<int>(seed % 3), seed), sym);
        screen("orthogonal seed " + std::to_string(seed),
               orthogonal(2 + static_cast<int>(seed % 3), 2 + static_cast<int>((seed / 3) % 3), seed), orth);
    }
    long bad = 0;
    for (const auto& [name, T] : {std::make_pair(std::string("symmetric"), sym), std::make_pair(std::string("orthogonal"), orth)}) {
        std::cout << name << " polygons " << T.polygons << " (skipped, collinear: " << T.skipped
                  << "): rotations equal to the definition " << T.correct << ", rejected " << T.rejected
                  << ", wrong " << T.wrong << ", other errors " << T.other << "; coincident candidates processed "
                  << T.coincident << "\n";
        bad += T.rejected + T.wrong + T.other;
        if (T.coincident == 0) {
            std::cerr << "FAILED: no coincident events in the " << name << " family\n";
            ++bad;
        }
    }
    std::cout << "test_coincident_events: " << bad << " failures\n";
    return bad == 0 ? 0 : 1;
}
