// Step 4 groundwork: the staircase S_theta(u) through the whole rotation, by brute force.
//
// In the axes C_theta (quadrant q, t = tan(phi)) a point's local coordinates are linear in
// t. Every combinatorial change of a staircase listed in Section 4.2 is one of:
//   (A) two vertices aligned horizontally or vertically (a step merge or split, a ray
//       event, a tip or vertex met by a ray from u): linear in t, a rational angle;
//   (B) a "corner point" (x of one vertex, y of another) on the line of an edge (the hinge
//       of a step hits an edge, an oblique segment degenerates, a foot of a foot meets a
//       vertex): quadratic in t.
// The test collects every such candidate angle in each quadrant, takes exact rational
// angles between consecutive candidates, and checks that the staircase's combinatorial
// structure (its steps: end vertices and oblique edge) is the same at two angles in each
// interval. Any change between candidates would be an event missing from the catalogue.
// The resulting sequence of staircases is the reference the maintained staircase
// (Lemmas 9-12) must reproduce.
#include "choi/algebraic.hpp"
#include "choi/staircase.hpp"
#include "polygons.hpp"

#include <iostream>

using choi::Rational;
using choi::RealRoot;

static long failures = 0, checks = 0;
static void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 10) std::cerr << "FAILED: " << what << "\n";
}

// Local coordinates as linear polynomials in t: X = x0 + x1 t, Y = y0 + y1 t.
struct Lin {
    Rational c0, c1;
};
static std::pair<Lin, Lin> local_lin(const prs::Point& p, int q) {
    Rational X = p.x, Y = p.y;
    for (int k = 0; k < q; ++k) {
        Rational nx = Y, ny = -X;
        X = nx;
        Y = ny;
    }
    return {{X, Y}, {Y, -X}};
}
static std::vector<Rational> mul(const Lin& a, const Lin& b) { return {a.c0 * b.c0, a.c0 * b.c1 + a.c1 * b.c0, a.c1 * b.c1}; }
static Lin sub(const Lin& a, const Lin& b) { return {a.c0 - b.c0, a.c1 - b.c1}; }
// Polynomials in t (coefficients from degree 0).
using Poly = std::vector<Rational>;
static Poly P_(const Lin& a) { return {a.c0, a.c1}; }
static Poly pmul(const Poly& a, const Poly& b) {
    Poly r(a.size() + b.size() - 1, Rational(0));
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j) r[i + j] += a[i] * b[j];
    return r;
}
static Poly padd(const Poly& a, const Poly& b, int sign = 1) {
    Poly r(std::max(a.size(), b.size()), Rational(0));
    for (size_t i = 0; i < a.size(); ++i) r[i] += a[i];
    for (size_t i = 0; i < b.size(); ++i) r[i] += sign * b[i];
    return r;
}
// A coordinate N/D.
struct Frac {
    Poly N, D;
};
static Frac of(const Lin& a) { return {P_(a), {Rational(1)}}; }

using Signature = std::vector<std::tuple<int, int, int>>;
static Signature signature(const choi::Staircase<Rational>& S) {
    Signature s;
    for (const auto& st : S.steps) s.emplace_back(st.a, st.b, st.oblique);
    return s;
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
            std::vector<std::pair<Lin, Lin>> L;
            for (int i = 0; i < n; ++i) L.push_back(local_lin(P.vertex(i), q));
            // Candidate angles t >= 0.
            std::vector<RealRoot> cand{RealRoot(Rational(0))};
            auto add_roots = [&](std::vector<Rational> c) {
                while (!c.empty() && c.back() == 0) c.pop_back();
                if (c.size() < 2) return;
                for (auto& r : RealRoot::real_roots(c))
                    if (r > RealRoot(Rational(0))) cand.push_back(r);
            };
            for (int i = 0; i < n; ++i)
                for (int j = i + 1; j < n; ++j) {
                    add_roots({L[i].second.c0 - L[j].second.c0, L[i].second.c1 - L[j].second.c1});  // same y
                    add_roots({L[i].first.c0 - L[j].first.c0, L[i].first.c1 - L[j].first.c1});      // same x
                }
            for (int a = 0; a < n; ++a)
                for (int b = 0; b < n; ++b) {
                    if (a == b) continue;
                    const Lin X = L[a].first, Y = L[b].second;  // corner (x of a, y of b)
                    for (int e = 0; e < n; ++e) {
                        const auto& E1 = L[e];
                        const auto& E2 = L[P.next(e)];
                        // (E2.X - E1.X)(Y - E1.Y) - (E2.Y - E1.Y)(X - E1.X) = 0
                        auto m1 = mul(sub(E2.first, E1.first), sub(Y, E1.second));
                        auto m2 = mul(sub(E2.second, E1.second), sub(X, E1.first));
                        add_roots({m1[0] - m2[0], m1[1] - m2[1], m1[2] - m2[2]});
                    }
                }
            // Corner (X, Y) on the line of edge e, X and Y rational functions of t.
            auto corner_on_edge = [&](const Frac& X, const Frac& Y, int e, std::vector<RealRoot>& out) {
                const auto& E1 = L[e];
                const auto& E2 = L[P.next(e)];
                const Poly dX = padd(P_(E2.first), P_(E1.first), -1), dY = padd(P_(E2.second), P_(E1.second), -1);
                // dX (Ny - E1y Dy) Dx - dY (Nx - E1x Dx) Dy
                const Poly a = pmul(pmul(dX, padd(Y.N, pmul(P_(E1.second), Y.D), -1)), X.D);
                const Poly b = pmul(pmul(dY, padd(X.N, pmul(P_(E1.first), X.D), -1)), Y.D);
                Poly c = padd(a, b, -1);
                while (!c.empty() && c.back() == 0) c.pop_back();
                if (c.size() < 2) return;
                for (auto& r : RealRoot::real_roots(c))
                    if (r > RealRoot(Rational(0))) out.push_back(r);
            };
            std::sort(cand.begin(), cand.end());
            cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
            // Per reflex vertex u: corners built from the feet of u's leftward and downward
            // rays (the hinges of the first and last steps, Section 4.2), for every edge the
            // feet may lie on.
            std::vector<std::vector<RealRoot>> per_u(n);
            for (int u = 0; u < n; ++u) {
                if (!P.is_reflex(u)) continue;
                auto& c = per_u[u];
                c = cand;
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
                std::sort(c.begin(), c.end());
                c.erase(std::unique(c.begin(), c.end()), c.end());
                events += static_cast<long>(c.size());
            }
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
