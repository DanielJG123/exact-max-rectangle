// The paper's O(n) construction (staircase: the end-only traversal of the boundary of u's
// visibility polygon) against the O(n log n) slab sweep (staircase_by_sweep), which
// test_staircase checks against the definition. Compared exactly, node by node after
// merging pieces that continue one another: positions, piece kinds, oblique edges, vertex
// labels, and the steps. Angles: rational, algebraic, and "just after" angles at which
// two vertices are aligned (as the maintained staircase constructs S(q) at ray events).
#include "choi/algebraic.hpp"
#include "choi/infinitesimal.hpp"
#include "choi/staircase.hpp"
#include "polygons.hpp"

#include <iostream>
#include <random>

using choi::FieldValue;
using choi::Infinitesimal;
using choi::Rational;

static long failures = 0, checks = 0, compared = 0, both_degenerate = 0;

template <class FT>
static std::vector<choi::StaircaseNode<FT>> canonical(const std::vector<choi::StaircaseNode<FT>>& nodes) {
    std::vector<choi::StaircaseNode<FT>> out;
    for (const auto& n : nodes) {
        if (!out.empty() && sgn(FT(n.p.x - out.back().p.x)) == 0 && sgn(FT(n.p.y - out.back().p.y)) == 0) {
            if (n.vertex >= 0) out.back().vertex = n.vertex;
            continue;
        }
        if (out.size() >= 2 && out.back().vertex < 0 && out.back().incoming == n.incoming &&
            (n.incoming != choi::Piece::Oblique || out.back().edge == n.edge)) {
            const auto& a = out[out.size() - 2].p;
            const auto& b = out.back().p;
            if (sgn(FT((b.x - a.x) * (n.p.y - a.y) - (b.y - a.y) * (n.p.x - a.x))) == 0) out.pop_back();
        }
        out.push_back(n);
    }
    return out;
}

template <class FT>
static void run(const prs::SimplePolygon& P, int q, const FT& t, const std::string& name) {
    for (int u = 0; u < P.size(); ++u) {
        if (!P.is_reflex(u)) continue;
        bool ok1 = true, ok2 = true;
        choi::Staircase<FT> A, B;
        try {
            A = choi::staircase_by_sweep(P, u, q, t);
        } catch (const prs::DegenerateInput&) {
            ok1 = false;
        }
        try {
            B = choi::staircase(P, u, q, t);
        } catch (const prs::DegenerateInput& e) {
            ok2 = false;
            if (ok1 && ++failures <= 10)
                std::cerr << "FAILED " << name << " q=" << q << " u=" << u << ": only the traversal is degenerate: "
                          << e.what() << std::endl;
        }
        ++checks;
        if (!ok1 && !ok2) ++both_degenerate;
        if (!ok1 && ok2 && ++failures <= 10)
            std::cerr << "FAILED " << name << " q=" << q << " u=" << u << ": only the sweep is degenerate" << std::endl;
        if (!ok1 || !ok2) continue;
        ++compared;
        const auto a = canonical(A.nodes), b = canonical(B.nodes);
        bool same = a.size() == b.size() && A.left_edge == B.left_edge && A.down_edge == B.down_edge &&
                    A.steps.size() == B.steps.size();
        for (size_t i = 0; same && i < a.size(); ++i)
            same = sgn(FT(a[i].p.x - b[i].p.x)) == 0 && sgn(FT(a[i].p.y - b[i].p.y)) == 0 &&
                   a[i].incoming == b[i].incoming && a[i].vertex == b[i].vertex &&
                   (a[i].incoming != choi::Piece::Oblique || a[i].edge == b[i].edge);
        for (size_t i = 0; same && i < A.steps.size(); ++i)
            same = A.steps[i].a == B.steps[i].a && A.steps[i].b == B.steps[i].b &&
                   A.steps[i].oblique == B.steps[i].oblique;
        if (!same && ++failures <= 10)
            std::cerr << "FAILED " << name << " q=" << q << " u=" << u << ": the constructions differ (" << a.size()
                      << " vs " << b.size() << " nodes)" << std::endl;
    }
}

int main() {
    std::mt19937_64 g(57);
    std::vector<choi::RealRoot> roots;
    while (roots.size() < 8) {
        std::vector<Rational> c{Rational(-static_cast<int>(2 + g() % 9)), Rational(static_cast<int>(g() % 5)), Rational(1)};
        for (auto& r : choi::RealRoot::real_roots(c))
            if (!r.is_rational() && r > choi::RealRoot(Rational(0))) roots.push_back(r);
    }
    for (int s = 0; s < 150; ++s) {
        const auto ring = s % 3 == 0 ? prs_test::star(8 + s % 50, s, 0.05)
                        : s % 3 == 1 ? prs_test::comb(1 + s % 8, s)
                                     : prs_test::spiral(2 + s % 12, s);
        const prs::SimplePolygon P(ring);
        const std::string name = std::to_string(s);
        for (int q = 0; q < 4; ++q) {
            run<Rational>(P, q, Rational(static_cast<int>(g() % 400), 97), "rational/" + name);
            if (s % 5 == 0)
                run<FieldValue>(P, q, FieldValue::generator(roots[static_cast<size_t>(s + q) % roots.size()]),
                                "algebraic/" + name);
            // Just after an angle at which two vertices are level: in C_theta the y of a
            // point is Y - tX after q quarter turns, so t = (Y_i - Y_j) / (X_i - X_j).
            for (int k = 0; k < 3; ++k) {
                const int i = static_cast<int>(g() % static_cast<unsigned>(P.size()));
                const int j = static_cast<int>(g() % static_cast<unsigned>(P.size()));
                const auto a = choi::local_coordinates(P.vertex(i), q, Rational(0));
                const auto b = choi::local_coordinates(P.vertex(j), q, Rational(0));
                if (i == j || a.x == b.x) continue;
                const Rational t = (a.y - b.y) / (a.x - b.x);
                if (t < 0) continue;
                run<Infinitesimal>(P, q, Infinitesimal::after(t), "after-alignment/" + name);
            }
        }
    }
    std::cout << "staircases compared: " << compared << " (both degenerate: " << both_degenerate << ")\n";
    std::cout << "test_staircase_construction: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
