// The paper's O(n) traversal (staircase_traversal.hpp, with readings R1 and R2) against
// the staircase from the definition (staircase.hpp, itself checked against the whole
// boundary in test_staircase), compared as exact polylines after merging collinear
// pieces. Polygons that wind (spirals, combs) and stars; rational and algebraic angles;
// all four quadrants; every reflex vertex.
#include "choi/algebraic.hpp"
#include "choi/staircase_traversal.hpp"
#include "polygons.hpp"

#include <cstdlib>
#include <iostream>
#include <random>

using choi::FieldValue;
using choi::Rational;

static long failures = 0, checks = 0, spike_cases = 0;

template <class FT>
static std::vector<choi::LocalPoint<FT>> polyline(const std::vector<choi::StaircaseNode<FT>>& nodes) {
    std::vector<choi::LocalPoint<FT>> out;
    for (const auto& n : nodes) {
        if (!out.empty() && sgn(FT(n.p.x - out.back().x)) == 0 && sgn(FT(n.p.y - out.back().y)) == 0) continue;
        while (out.size() >= 2) {
            const auto& a = out[out.size() - 2];
            const auto& b = out.back();
            if (sgn(FT((b.x - a.x) * (n.p.y - a.y) - (b.y - a.y) * (n.p.x - a.x))) != 0) break;
            out.pop_back();  // b lies on the line a -> n (the staircase is monotone, so between them)
        }
        out.push_back(n.p);
    }
    return out;
}

template <class FT>
static void run(const prs::SimplePolygon& P, int q, const FT& t, const std::string& name, long& compared) {
    for (int u = 0; u < P.size(); ++u) {
        if (!P.is_reflex(u)) continue;
        choi::Staircase<FT> S;
        try {
            S = choi::staircase(P, u, q, t);
        } catch (const prs::DegenerateInput&) {
            continue;
        }
        ++compared;
        ++checks;
        std::vector<choi::StaircaseNode<FT>> T;
        try {
            T = choi::staircase_by_traversal(P, S, q, t, std::getenv("BACKWARD_AS_VERTEX") != nullptr);
        } catch (const std::exception& e) {
            if (++failures <= 5) std::cerr << "FAILED " << name << " u=" << u << ": " << e.what() << "\n";
            continue;
        }
        const auto a = polyline(S.nodes), b = polyline(T);
        bool same = a.size() == b.size();
        for (size_t i = 0; same && i < a.size(); ++i)
            same = sgn(FT(a[i].x - b[i].x)) == 0 && sgn(FT(a[i].y - b[i].y)) == 0;
        if (!same) {
            ++failures;
            // Classify: an edge oblique on the true staircase but missing from the traversal,
            // whose start is a convex vertex with an edge on each side (a spike tip).
            std::vector<int> def_edges, trv_edges;
            for (const auto& nd : S.nodes)
                if (nd.incoming == choi::Piece::Oblique) def_edges.push_back(nd.edge);
            for (const auto& nd : T)
                if (nd.incoming == choi::Piece::Oblique) trv_edges.push_back(nd.edge);
            bool spike = false;
            for (int e : def_edges)
                if (std::find(trv_edges.begin(), trv_edges.end(), e) == trv_edges.end() && !P.is_reflex(e)) spike = true;
            if (spike) ++spike_cases;
            else std::cerr << "UNCLASSIFIED mismatch " << name << " q=" << q << " u=" << u << std::endl;
        }
    }
}

int main() {
    std::mt19937_64 g(31);
    long compared = 0;
    std::vector<choi::RealRoot> roots;
    while (roots.size() < 8) {
        std::vector<Rational> c{Rational(-static_cast<int>(2 + g() % 9)), Rational(static_cast<int>(g() % 5)), Rational(1)};
        for (auto& r : choi::RealRoot::real_roots(c))
            if (!r.is_rational() && r > choi::RealRoot(Rational(0))) roots.push_back(r);
    }
    for (int s = 0; s < 240; ++s) {
        const auto ring = s % 3 == 0 ? prs_test::star(8 + s % 60, s, 0.05)
                        : s % 3 == 1 ? prs_test::comb(1 + s % 9, s)
                                     : prs_test::spiral(2 + s % 14, s);
        const prs::SimplePolygon P(ring);
        for (int q = 0; q < 4; ++q) {
            run<Rational>(P, q, Rational(static_cast<int>(g() % 400), 97), "rational/" + std::to_string(s), compared);
            if (s % 4 == 0)
                run<FieldValue>(P, q, FieldValue::generator(roots[(s + q) % roots.size()]), "algebraic/" + std::to_string(s),
                                compared);
        }
    }
    std::cout << "staircases compared: " << compared << "\n";
    std::cout << "test_staircase_traversal: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
