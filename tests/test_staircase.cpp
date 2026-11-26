// Staircases at fixed angles against the definition: at every height h between the
// feet, the staircase must sit at L(h) = sup{ b_x : b on the WHOLE polygon boundary,
// h < b_y < u_y, b_x < u_x } (the rectangle with diagonal u p lies in P exactly when no
// boundary point is in its interior). This also checks the paper's premise that only the
// chain from eta-bar(u) to delta-bar(u) matters. Angles: rational t and irrational
// algebraic t, all four quadrants, every reflex vertex.
#include "choi/algebraic.hpp"
#include "choi/staircase.hpp"
#include "polygons.hpp"

#include <iostream>
#include <random>

using choi::FieldValue;
using choi::Rational;

static long failures = 0, checks = 0;
static void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 10) std::cerr << "FAILED: " << what << "\n";
}

template <class FT>
static bool brute_L(const prs::SimplePolygon& P, int quadrant, const FT& t, int u, const FT& h, FT& out) {
    const auto U = choi::local_coordinates(P.vertex(u), quadrant, t);
    bool have = false;
    auto offer = [&](const FT& x, const FT& y) {
        if (sgn(FT(y - h)) < 0 || sgn(FT(y - U.y)) > 0 || sgn(FT(x - U.x)) >= 0) return;
        if (!have || sgn(FT(x - out)) > 0) {
            out = x;
            have = true;
        }
    };
    for (int i = 0; i < P.size(); ++i) {
        const auto a = choi::local_coordinates(P.vertex(i), quadrant, t);
        const auto b = choi::local_coordinates(P.vertex(P.next(i)), quadrant, t);
        // Closed sub-segment with h <= y <= u_y: its x-maximum is at an endpoint or a cut.
        const FT lo = sgn(FT(a.y - b.y)) < 0 ? a.y : b.y, hi = sgn(FT(a.y - b.y)) < 0 ? b.y : a.y;
        if (sgn(FT(hi - h)) <= 0 || sgn(FT(lo - U.y)) >= 0) continue;  // no part strictly inside the band
        offer(a.x, a.y);
        offer(b.x, b.y);
        for (const FT& y : {h, U.y})
            if (sgn(FT(lo - y)) < 0 && sgn(FT(y - hi)) < 0) offer(FT(a.x + (y - a.y) * (b.x - a.x) / (b.y - a.y)), y);
    }
    return have;
}

template <class FT>
static void run(const prs::SimplePolygon& P, int quadrant, const FT& t, const std::string& name, long& built,
                long& rejected) {
    for (int u = 0; u < P.size(); ++u) {
        if (!P.is_reflex(u)) continue;
        choi::Staircase<FT> S;
        try {
            S = choi::staircase(P, u, quadrant, t);
        } catch (const prs::DegenerateInput&) {
            ++rejected;
            continue;
        } catch (const std::exception& e) {
            check(false, name + ": " + e.what());
            continue;
        }
        ++built;
        const auto& N = S.nodes;
        bool monotone = true;
        for (size_t i = 1; i < N.size(); ++i)
            monotone = monotone && sgn(FT(N[i].p.x - N[i - 1].p.x)) >= 0 && sgn(FT(N[i].p.y - N[i - 1].p.y)) <= 0;
        check(monotone, name + ": staircase monotone");
        // Compare with L(h) in the middle of every non-horizontal piece.
        for (size_t i = 1; i < N.size(); ++i) {
            if (N[i].incoming == choi::Piece::Horizontal) continue;
            const FT h = (N[i - 1].p.y + N[i].p.y) / FT(2);
            const FT x = (N[i - 1].p.x + N[i].p.x) / FT(2);
            FT L;
            const bool have = brute_L(P, quadrant, t, u, h, L);
            check(have && sgn(FT(L - x)) == 0, name + ": staircase at L(h)");
        }
        // Every node lies at L of the heights just above and below it (no missing jumps):
        // the horizontal pieces end exactly where L jumps.
        for (size_t i = 1; i + 1 < N.size(); ++i) {
            if (N[i].incoming != choi::Piece::Horizontal) continue;
            const FT y = N[i].p.y;
            const FT below = (y + N[i + 1].p.y) / FT(2);
            FT L;
            if (sgn(FT(N[i + 1].p.y - y)) < 0 && brute_L(P, quadrant, t, u, below, L))
                check(sgn(FT(L - N[i + 1].p.x)) <= 0 && sgn(FT(L - N[i].p.x)) >= 0, name + ": jump target");
        }
        check(S.steps.front().a == choi::Step::left_foot && S.steps.back().b == choi::Step::down_foot,
              name + ": steps run from foot to foot");
    }
}

int main() {
    std::mt19937_64 g(31);
    long built = 0, rejected = 0;
    // Irrational tangents.
    std::vector<choi::RealRoot> roots;
    while (roots.size() < 8) {
        std::vector<Rational> c{Rational(-static_cast<int>(2 + g() % 9)), Rational(static_cast<int>(g() % 5)), Rational(1)};
        for (auto& r : choi::RealRoot::real_roots(c))
            if (!r.is_rational() && r > choi::RealRoot(Rational(0))) roots.push_back(r);
    }
    for (int s = 0; s < 60; ++s) {
        const auto ring = s % 3 == 0 ? prs_test::star(8 + s, s, 0.05)
                        : s % 3 == 1 ? prs_test::comb(1 + s % 7, s)
                                     : prs_test::spiral(2 + s % 9, s);
        const prs::SimplePolygon P(ring);
        for (int q = 0; q < 4; ++q) {
            const Rational tr(static_cast<int>(g() % 300), 97);
            run<Rational>(P, q, tr, "rational/" + std::to_string(s), built, rejected);
            if (s % 2 == 0) {
                const FieldValue ta = FieldValue::generator(roots[(s + q) % roots.size()]);
                run<FieldValue>(P, q, ta, "algebraic/" + std::to_string(s), built, rejected);
            }
        }
    }
    std::cout << "staircases built " << built << " (quadrant not in P at " << rejected << ")\n";
    std::cout << "test_staircase: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
