// Check of the B1 pinwheel ends with a corner contact (spec/03 3.9): each must be reported by
// type B2 or B3 as the same rectangle (orientation modulo a quarter turn, exact area, its
// contacts among the pinwheel rectangle's four side contacts and the touched edge).
// Polygons, helpers and classification copied from test_type_b1.cpp (incremental mode only).
//
// Header of test_type_b1.cpp:
// Type B1 (Section 4.4) against the brute-force reference (tests/b_reference.hpp).
//
// A B1 rectangle has a side contact on each side, so it is a determining set with each of
// its four contacts on top, at theta + k pi/2. The paper finds each one from one top vertex
// only for part of its feasible interval: with u on top it handles the bottom contact q left
// of u (a tip of S_theta(u)) and leaves the case q right of u to another vertex (Section
// 4.4). So the comparison is over all top vertices together, by geometric rectangle: the
// four contacts, the orientation modulo a quarter turn (t), and the exact area.
// - Every local maximum of the reference must be found.
// - Every local maximum found must be in the reference, except an end of an interval J
//   where the rectangle is still feasible beyond J (the hand-over between top vertices);
//   such an end is a feasible rectangle, and its area must not exceed the reference's
//   largest local maximum of the same rectangle family.
#include "b_reference.hpp"
#include "choi/mirror.hpp"
#include "choi/type_b.hpp"
#include "choi/type_b3.hpp"
#include "polygons.hpp"

#include <array>
#include <chrono>
#include <iostream>
#include <map>
#include <random>

using choi::Angle;
using choi::Rational;
using choi::RealRoot;

static long failures = 0, checks = 0;
static bool check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 20) std::cerr << "FAILED: " << what << "\n";
    return ok;
}

// The reference test's notched square: m V-shaped notches on each side pointing inwards.
static prs_test::Ring notched(int m, unsigned seed) {
    std::mt19937_64 g(seed);
    std::uniform_real_distribution<double> jit(-0.03, 0.03), depth(0.15, 0.45);
    prs_test::Ring r;
    const double cx[4] = {-1, 1, 1, -1}, cy[4] = {-1, -1, 1, 1};
    for (int k = 0; k < 4; ++k) {
        const double ax = cx[k], ay = cy[k], bx = cx[(k + 1) % 4], by = cy[(k + 1) % 4];
        const double nx = -(by - ay) / 2, ny = (bx - ax) / 2;
        r.emplace_back(ax + jit(g), ay + jit(g));
        for (int j = 0; j < m; ++j) {
            const double s0 = (j + 0.25) / m, s1 = (j + 0.5) / m, s2 = (j + 0.75) / m;
            const double d = depth(g);
            r.emplace_back(ax + s0 * (bx - ax) + jit(g) / 3, ay + s0 * (by - ay) + jit(g) / 3);
            r.emplace_back(ax + s1 * (bx - ax) + d * nx + jit(g), ay + s1 * (by - ay) + d * ny + jit(g));
            r.emplace_back(ax + s2 * (bx - ax) + jit(g) / 3, ay + s2 * (by - ay) + jit(g) / 3);
        }
    }
    return r;
}

// A rectangle: its contacts (sorted), t (orientation modulo a quarter turn) and area.
struct Rect {
    std::array<int, 4> contacts;
    RealRoot t, area;
    bool endpoint;
    int top;  // the top vertex that reported it
    std::array<int, 4> sides;  // top, left, bottom, right
    int quadrant;
};
static bool less_rect(const Rect& x, const Rect& y) {
    if (x.contacts != y.contacts) return x.contacts < y.contacts;
    return x.t < y.t;
}
static Rect make(int u, int l, int b, int r, int quadrant, const RealRoot& t, const RealRoot& area, bool endpoint) {
    Rect x{{u, l, b, r}, t, area, endpoint, u, {u, l, b, r}, quadrant};
    std::sort(x.contacts.begin(), x.contacts.end());
    return x;
}
static std::string show(const Rect& x) {
    return "{contacts " + std::to_string(x.contacts[0]) + " " + std::to_string(x.contacts[1]) + " " +
           std::to_string(x.contacts[2]) + " " + std::to_string(x.contacts[3]) + ", t " + std::to_string(x.t.approx()) +
           ", area " + std::to_string(x.area.approx()) + (x.endpoint ? ", end" : "") + ", top " + std::to_string(x.top) + "}";
}

struct Other {  // a B2 or B3 local maximum, mapped to P
    std::vector<int> contacts;  // side contacts
    int edge;
    RealRoot t, area;
    bool endpoint;
    std::string how;
};

int main(int argc, char** argv) {
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 30;
    const int first = argc > 2 ? std::atoi(argv[2]) : 0;
    const auto t0 = std::chrono::steady_clock::now();
    long deferred = 0, confirmed = 0;
    for (int s = first; s < polygons; ++s) {
        const auto ring = s % 3 == 1 ? prs_test::star(12, 200 + s, 0.05) : notched(1 + (s / 3) % 2, 200 + s);
        const prs::SimplePolygon P(ring);
        const choi::EventMap M(P);
        const bref::Reference R(P);
        const std::string where = "polygon " + std::to_string(s);
        std::vector<Rect> ours, ref;
        for (int u = 0; u < P.size(); ++u) {
            if (!P.is_reflex(u)) continue;
            for (const auto& Z : R.determining_sets(u, bref::Pattern::B1))
                for (const auto& m : R.local_maxima(Z))
                    ref.push_back(make(Z.top, Z.left, Z.bottom, Z.right, m.th.quadrant(), m.th.t, m.area, m.endpoint));
            if (!choi::DoubleStaircase::tangent_range(P, u)) continue;
            const choi::TypeB1 B(M, u);
            for (const auto& m : B.maxima())
                ours.push_back(make(m.u, m.left, m.bottom, m.right, m.th.quadrant(), m.th.t, m.area, m.endpoint));
        }
        auto dedup = [](std::vector<Rect>& v) {
            std::sort(v.begin(), v.end(), less_rect);
            v.erase(std::unique(v.begin(), v.end(), [](const Rect& x, const Rect& y) { return !less_rect(x, y) && !less_rect(y, x); }),
                    v.end());
        };
        dedup(ref);
        dedup(ours);
        auto found_elsewhere = [&](const Rect& x) {
            for (const auto& o : ours)
                if (o.t == x.t && o.area == x.area) return true;
            return false;
        };
        struct Case {
            Rect x;
            std::vector<std::pair<int, int>> touches;  // (edge, corner: 0 BL, 1 BR, 2 TL, 3 TR)
        };
        std::vector<Case> cases;
        size_t i = 0, j = 0;
        while (i < ours.size() || j < ref.size()) {
            if (j == ref.size() || (i < ours.size() && less_rect(ours[i], ref[j]))) {
                ++i;
            } else if (i == ours.size() || less_rect(ref[j], ours[i])) {
                const Rect& x = ref[j++];
                if (found_elsewhere(x)) continue;
                const Angle a(x.quadrant, x.t);
                auto L = [&](int w) { return choi::local_at(P.vertex(w), a); };
                const bool pin = sgn(L(x.sides[2]).x - L(x.sides[0]).x) > 0 && sgn(L(x.sides[3]).y - L(x.sides[1]).y) > 0;
                const auto T = L(x.sides[0]).y, Lx = L(x.sides[1]).x, Bv = L(x.sides[2]).y, Rx = L(x.sides[3]).x;
                const std::pair<choi::FieldValue, choi::FieldValue> corners[4] = {{Lx, Bv}, {Rx, Bv}, {Lx, T}, {Rx, T}};
                std::vector<std::pair<int, int>> touches;
                for (int e = 0; e < P.size(); ++e) {
                    const auto E1 = L(e), E2 = L(P.next(e));
                    for (int c = 0; c < 4; ++c) {
                        const auto& [cx, cy] = corners[c];
                        if (sgn((E2.x - E1.x) * (cy - E1.y) - (E2.y - E1.y) * (cx - E1.x)) == 0 &&
                            choi::on_closed_segment(E1, E2, choi::LocalValue{cx, cy}))
                            touches.emplace_back(e, c);
                    }
                }
                if (pin && x.endpoint && !touches.empty()) cases.push_back({x, touches});
            } else {
                ++i, ++j;
            }
        }
        if (cases.empty()) continue;
        // B2 and B3 maxima from every reflex vertex, on P and on its mirror image.
        std::vector<Other> others;
        auto collect = [&](const prs::SimplePolygon& Q, const choi::EventMap& MQ, const choi::Mirror* Mi) {
            auto o = [&](int w) { return Mi ? Mi->vertex_to_original(w) : w; };
            auto oe = [&](int e) { return Mi ? Mi->edge_to_original(e) : e; };
            auto ot = [&](const RealRoot& t) { return Mi ? choi::Mirror::t_to_original(t) : t; };
            const std::string tag = Mi ? "mirror " : "";
            for (int u = 0; u < Q.size(); ++u) {
                if (!Q.is_reflex(u) || !choi::DoubleStaircase::tangent_range(Q, u)) continue;
                const choi::TypeB2 B2(MQ, u);
                for (const auto& m : B2.maxima()) {
                    std::vector<int> sc = m.kind == 2 ? std::vector<int>{o(m.u), o(m.left), o(m.bottom)}
                                                      : std::vector<int>{o(m.u), o(m.bottom), o(m.right)};
                    others.push_back({sc, oe(m.edge), ot(m.th.t), m.area, m.endpoint,
                                      tag + "B2 kind " + std::to_string(m.kind) + " top " + std::to_string(o(m.u))});
                }
                const choi::TypeB3 B3(MQ, u);
                for (const auto& m : B3.maxima())
                    others.push_back({{o(m.u), o(m.right)}, oe(m.edge), ot(m.th.t), m.area, m.endpoint,
                                      tag + "B3 top " + std::to_string(o(m.u)) +
                                          (m.corner >= 0 ? ", corner at vertex " + std::to_string(o(m.corner)) : ", midpoint")});
            }
        };
        collect(P, M, nullptr);
        const choi::Mirror Mi(P);
        const choi::EventMap MM(Mi.polygon());
        collect(Mi.polygon(), MM, &Mi);
        static const char* cname[4] = {"BL", "BR", "TL", "TR"};
        for (const auto& c : cases) {
            ++deferred;
            std::cout << where << ": pinwheel end " << show(c.x) << ", sides T L B R " << c.x.sides[0] << " " << c.x.sides[1]
                      << " " << c.x.sides[2] << " " << c.x.sides[3] << ", q " << c.x.quadrant << ", corner contacts:";
            for (const auto& [e, k] : c.touches) std::cout << " " << cname[k] << " on edge " << e;
            std::cout << "\n";
            bool ok = false;
            for (const auto& m : others) {
                if (!(m.t == c.x.t && m.area == c.x.area)) continue;
                bool subset = true;
                for (int w : m.contacts) subset = subset && std::find(c.x.sides.begin(), c.x.sides.end(), w) != c.x.sides.end();
                bool edge_ok = false;
                for (const auto& tc : c.touches) edge_ok = edge_ok || tc.first == m.edge;
                std::cout << "    same t and exact area: " << m.how << ", sc";
                for (int w : m.contacts) std::cout << " " << w;
                std::cout << ", edge " << m.edge << (m.endpoint ? ", interval end" : ", interior")
                          << (subset && edge_ok ? "  [contacts match]" : "  [contacts differ]") << "\n";
                ok = ok || (subset && edge_ok);
            }
            confirmed += ok;
            check(ok, where + ": pinwheel end not reported by B2 or B3 " + show(c.x));
        }
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "pinwheel ends with a corner contact " << deferred << ", reported by B2 or B3 as the same rectangle " << confirmed
              << "; " << secs << " s\n";
    std::cout << "check_b1_pinwheel_ends: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
