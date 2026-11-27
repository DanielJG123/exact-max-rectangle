// The brute-force event catalogue of S_theta(u) (shared by test_event_catalogue and
// test_maintained_staircase).
//
// In the axes C_theta (quadrant q, t = tan(phi)) a point's local coordinates are linear in
// t. Every combinatorial change of a staircase listed in Section 4.2 is one of:
//   (A) two vertices aligned horizontally or vertically: linear in t, a rational angle;
//   (B) a "corner point" (x of one vertex, y of another) on the line of an edge: quadratic;
//   (C) a corner built from a foot of u's leftward or downward ray on the line of an edge
//       (the hinges of the first and last steps): cubic and quartic.
// candidates(P, q) returns, for each reflex vertex u, every such root t >= 0 in quadrant
// q, sorted, with t = 0 included. test_event_catalogue checks that the staircase does not
// change between consecutive candidates, so the list is a complete reference.
#pragma once

#include "choi/algebraic.hpp"
#include "choi/staircase.hpp"

#include <algorithm>
#include <tuple>
#include <vector>

namespace catalogue {

using choi::Rational;
using choi::RealRoot;

// Local coordinates as linear polynomials in t: X = x0 + x1 t, Y = y0 + y1 t.
struct Lin {
    Rational c0, c1;
};
inline std::pair<Lin, Lin> local_lin(const prs::Point& p, int q) {
    Rational X = p.x, Y = p.y;
    for (int k = 0; k < q; ++k) {
        Rational nx = Y, ny = -X;
        X = nx;
        Y = ny;
    }
    return {{X, Y}, {Y, -X}};
}
inline std::vector<Rational> mul(const Lin& a, const Lin& b) {
    return {a.c0 * b.c0, a.c0 * b.c1 + a.c1 * b.c0, a.c1 * b.c1};
}
inline Lin sub(const Lin& a, const Lin& b) { return {a.c0 - b.c0, a.c1 - b.c1}; }
using Poly = std::vector<Rational>;
inline Poly P_(const Lin& a) { return {a.c0, a.c1}; }
inline Poly pmul(const Poly& a, const Poly& b) {
    Poly r(a.size() + b.size() - 1, Rational(0));
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j) r[i + j] += a[i] * b[j];
    return r;
}
inline Poly padd(const Poly& a, const Poly& b, int sign = 1) {
    Poly r(std::max(a.size(), b.size()), Rational(0));
    for (size_t i = 0; i < a.size(); ++i) r[i] += a[i];
    for (size_t i = 0; i < b.size(); ++i) r[i] += sign * b[i];
    return r;
}
struct Frac {
    Poly N, D;
};
inline Frac of(const Lin& a) { return {P_(a), {Rational(1)}}; }

using Signature = std::vector<std::tuple<int, int, int>>;
template <class FT>
Signature signature(const choi::Staircase<FT>& S) {
    Signature s;
    for (const auto& st : S.steps) s.emplace_back(st.a, st.b, st.oblique);
    return s;
}

// Candidate event angles (t >= 0) in quadrant q for every reflex vertex u (empty for
// convex vertices). `pairs_only` skips the foot-based corners (family C).
inline std::vector<std::vector<RealRoot>> candidates(const prs::SimplePolygon& P, int q, bool pairs_only = false) {
    const int n = P.size();
    std::vector<std::pair<Lin, Lin>> L;
    for (int i = 0; i < n; ++i) L.push_back(local_lin(P.vertex(i), q));
    std::vector<RealRoot> cand{RealRoot(Rational(0))};
    auto add_roots = [&](std::vector<Rational> c, std::vector<RealRoot>& out) {
        while (!c.empty() && c.back() == 0) c.pop_back();
        if (c.size() < 2) return;
        for (auto& r : RealRoot::real_roots(c))
            if (r > RealRoot(Rational(0))) out.push_back(r);
    };
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            add_roots({L[i].second.c0 - L[j].second.c0, L[i].second.c1 - L[j].second.c1}, cand);  // same y
            add_roots({L[i].first.c0 - L[j].first.c0, L[i].first.c1 - L[j].first.c1}, cand);      // same x
        }
    for (int a = 0; a < n; ++a)
        for (int b = 0; b < n; ++b) {
            if (a == b) continue;
            const Lin X = L[a].first, Y = L[b].second;  // corner (x of a, y of b)
            for (int e = 0; e < n; ++e) {
                const auto& E1 = L[e];
                const auto& E2 = L[P.next(e)];
                auto m1 = mul(sub(E2.first, E1.first), sub(Y, E1.second));
                auto m2 = mul(sub(E2.second, E1.second), sub(X, E1.first));
                add_roots({m1[0] - m2[0], m1[1] - m2[1], m1[2] - m2[2]}, cand);
            }
        }
    auto corner_on_edge = [&](const Frac& X, const Frac& Y, int e, std::vector<RealRoot>& out) {
        const auto& E1 = L[e];
        const auto& E2 = L[P.next(e)];
        const Poly dX = padd(P_(E2.first), P_(E1.first), -1), dY = padd(P_(E2.second), P_(E1.second), -1);
        const Poly a = pmul(pmul(dX, padd(Y.N, pmul(P_(E1.second), Y.D), -1)), X.D);
        const Poly b = pmul(pmul(dY, padd(X.N, pmul(P_(E1.first), X.D), -1)), Y.D);
        add_roots(padd(a, b, -1), out);
    };
    std::sort(cand.begin(), cand.end());
    cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
    std::vector<std::vector<RealRoot>> per_u(n);
    for (int u = 0; u < n; ++u) {
        if (!P.is_reflex(u)) continue;
        auto& c = per_u[u];
        c = cand;
        if (!pairs_only) {
            std::vector<Frac> footX, footY;  // left foot's X on edge f; down foot's Y on edge f
            for (int f = 0; f < n; ++f) {
                const auto& F1 = L[f];
                const auto& F2 = L[P.next(f)];
                const Poly dX = padd(P_(F2.first), P_(F1.first), -1), dY = padd(P_(F2.second), P_(F1.second), -1);
                footX.push_back({padd(pmul(P_(F1.first), dY), pmul(padd(P_(L[u].second), P_(F1.second), -1), dX)), dY});
                footY.push_back({padd(pmul(P_(F1.second), dX), pmul(padd(P_(L[u].first), P_(F1.first), -1), dY)), dX});
            }
            for (int f = 0; f < n; ++f)
                for (int e = 0; e < n; ++e) {
                    for (int v = 0; v < n; ++v) {
                        corner_on_edge(footX[f], of(L[v].second), e, c);  // hinge of the first step
                        corner_on_edge(of(L[v].first), footY[f], e, c);   // hinge of the last step
                    }
                    for (int g = 0; g < n; ++g) corner_on_edge(footX[f], footY[g], e, c);  // single step
                }
        }
        std::sort(c.begin(), c.end());
        c.erase(std::unique(c.begin(), c.end()), c.end());
    }
    return per_u;
}

}  // namespace catalogue
