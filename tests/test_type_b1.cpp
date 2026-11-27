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
#include "choi/type_b.hpp"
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

int main(int argc, char** argv) {
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 9;
    const auto t0 = std::chrono::steady_clock::now();
    long rotations = 0, matched = 0, handovers = 0, ref_total = 0;
    long reevaluations = 0, corner_cuts = 0, found_other_contacts = 0, deferred_to_other_types = 0, pinwheel_not_lmr = 0, ref_pinwheel_end = 0, ref_pinwheel_interior = 0;
    for (int s = 0; s < polygons; ++s) {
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
            try {
                const choi::TypeB1 B(M, u);                   // incremental
                const choi::TypeB1 Bre(M, u, /*recompute=*/true);  // recomputed between events
                ++rotations;
                corner_cuts += Bre.corner_cuts();
                reevaluations += B.reevaluations();
                for (const auto& m : B.maxima())
                    ours.push_back(make(m.u, m.left, m.bottom, m.right, m.th.quadrant(), m.th.t, m.area, m.endpoint));
                // The two ways must give the same maxima, exactly.
                auto key = [](const choi::LocalMaxB& m) {
                    return std::make_tuple(m.left, m.bottom, m.right, m.th.q, m.th.t.approx(), m.endpoint);
                };
                auto sorted = [&](std::vector<choi::LocalMaxB> v) {
                    std::sort(v.begin(), v.end(), [&](const choi::LocalMaxB& x, const choi::LocalMaxB& y) {
                        if (key(x) != key(y)) return key(x) < key(y);
                        return x.th < y.th;
                    });
                    return v;
                };
                const auto a = sorted(B.maxima()), b = sorted(Bre.maxima());
                bool same = a.size() == b.size();
                for (size_t k = 0; same && k < a.size(); ++k)
                    same = a[k].left == b[k].left && a[k].bottom == b[k].bottom && a[k].right == b[k].right &&
                           a[k].th == b[k].th && a[k].area == b[k].area && a[k].endpoint == b[k].endpoint;
                check(same, where + " u " + std::to_string(u) + ": incremental and recomputed maxima differ (" +
                                std::to_string(a.size()) + " vs " + std::to_string(b.size()) + ")");
            } catch (const std::exception& e) {
                check(false, where + " u " + std::to_string(u) + ": " + e.what());
            }
        }
        // The reference lists each rectangle once per top contact: keep one copy.
        auto dedup = [](std::vector<Rect>& v) {
            std::sort(v.begin(), v.end(), less_rect);
            v.erase(std::unique(v.begin(), v.end(), [](const Rect& x, const Rect& y) { return !less_rect(x, y) && !less_rect(y, x); }),
                    v.end());
        };
        dedup(ref);
        dedup(ours);
        ref_total += static_cast<long>(ref.size());
        std::map<std::array<int, 4>, RealRoot> best;  // largest reference local maximum per contact set
        for (const auto& r : ref)
            if (!best.count(r.contacts) || r.area > best[r.contacts]) best[r.contacts] = r.area;
        // Pinwheel: q right of u and v above p, a configuration no top vertex processes.
        auto pinwheel = [&](const Rect& x) {
            const Angle a(x.quadrant, x.t);
            auto L = [&](int w) { return choi::local_at(P.vertex(w), a); };
            return sgn(L(x.sides[2]).x - L(x.sides[0]).x) > 0 && sgn(L(x.sides[3]).y - L(x.sides[1]).y) > 0;
        };
        for (const auto& r : ref)
            if (pinwheel(r)) ++(r.endpoint ? ref_pinwheel_end : ref_pinwheel_interior);
        // The same rectangle (orientation and area) found under other contacts.
        auto found_elsewhere = [&](const Rect& x) {
            for (const auto& o : ours)
                if (o.t == x.t && o.area == x.area) return true;
            return false;
        };
        size_t i = 0, j = 0;
        while (i < ours.size() || j < ref.size()) {
            if (j == ref.size() || (i < ours.size() && less_rect(ours[i], ref[j]))) {
                const Rect& x = ours[i++];
                const bool ok = x.endpoint && best.count(x.contacts) && x.area <= best[x.contacts];
                handovers += ok;
                check(ok, where + ": found but not in the reference " + show(x));
            } else if (i == ours.size() || less_rect(ref[j], ours[i])) {
                // A reference local maximum not found under its own contacts. Acceptable only as
                // spec/03 3.9 argues:
                // - it is the same rectangle found under other contacts; or
                // - it is a pinwheel (q right of u, v above p: dA/dtheta > 0, so only an end of an
                //   interval), and either a corner touches an edge there (a breaking configuration
                //   that is also of another type, found by that type's procedure), or it is not a
                //   local maximum of another B1 family through it (so it is no LMR).
                const Rect& x = ref[j++];
                if (found_elsewhere(x)) {
                    ++found_other_contacts;
                    continue;
                }
                const Angle a(x.quadrant, x.t);
                auto L = [&](int w) { return choi::local_at(P.vertex(w), a); };
                const bool pin = sgn(L(x.sides[2]).x - L(x.sides[0]).x) > 0 && sgn(L(x.sides[3]).y - L(x.sides[1]).y) > 0;
                const auto T = L(x.sides[0]).y, Lx = L(x.sides[1]).x, B = L(x.sides[2]).y, Rx = L(x.sides[3]).x;
                bool corner_contact = false, not_lmr = false;
                const std::pair<choi::FieldValue, choi::FieldValue> corners[4] = {{Lx, B}, {Rx, B}, {Lx, T}, {Rx, T}};
                for (int e = 0; e < P.size() && !corner_contact; ++e) {
                    const auto E1 = L(e), E2 = L(P.next(e));
                    for (const auto& [cx, cy] : corners)
                        if (sgn((E2.x - E1.x) * (cy - E1.y) - (E2.y - E1.y) * (cx - E1.x)) == 0 &&
                            choi::on_closed_segment(E1, E2, choi::LocalValue{cx, cy}))
                            corner_contact = true;
                }
                for (int w = 0; w < P.size() && !not_lmr; ++w) {
                    if (!P.is_reflex(w) || std::find(x.sides.begin(), x.sides.end(), w) != x.sides.end()) continue;
                    const auto W = L(w);
                    const bool in_x = sgn(W.x - Lx) > 0 && sgn(W.x - Rx) < 0, in_y = sgn(W.y - B) > 0 && sgn(W.y - T) < 0;
                    int side = -1;  // 0 top, 1 left, 2 bottom, 3 right
                    if (in_x && sgn(W.y - T) == 0) side = 0;
                    else if (in_y && sgn(W.x - Lx) == 0) side = 1;
                    else if (in_x && sgn(W.y - B) == 0) side = 2;
                    else if (in_y && sgn(W.x - Rx) == 0) side = 3;
                    if (side < 0) continue;
                    auto s2 = x.sides;
                    s2[static_cast<size_t>(side)] = w;
                    bool is_max = false;
                    for (const auto& m : R.local_maxima(bref::DS{bref::Pattern::B1, s2[0], s2[1], s2[2], s2[3]}))
                        if (m.th.quadrant() == x.quadrant && m.th.t == x.t) is_max = true;
                    not_lmr = !is_max;
                }
                if (pin && x.endpoint && corner_contact) {
                    ++deferred_to_other_types;
                } else if (pin && x.endpoint && not_lmr) {
                    ++pinwheel_not_lmr;
                } else {
                    check(false, where + ": in the reference but not found " + show(x) + (pin ? " (pinwheel)" : "") +
                                     (corner_contact ? " (corner contact)" : ""));
                }
            } else {
                check(ours[i].area == ref[j].area, where + ": area differs " + show(ours[i]) + " vs " + show(ref[j]));
                ++matched, ++i, ++j;
            }
        }
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "rotations " << rotations << ", reference B1 local maxima " << ref_total << ": matched " << matched
              << ", same rectangle under other contacts " << found_other_contacts << ", pinwheel ends with a corner contact "
              << "(another type's) " << deferred_to_other_types << ", pinwheel ends that are no LMR " << pinwheel_not_lmr << "\n";
    std::cout << "reference pinwheel maxima: interval ends " << ref_pinwheel_end << ", interior " << ref_pinwheel_interior
              << "; hand-over ends found " << handovers << "; windows split by a corner cut " << corner_cuts << "; incremental re-evaluations " << reevaluations << "; " << secs << " s\n";
    std::cout << "test_type_b1: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
