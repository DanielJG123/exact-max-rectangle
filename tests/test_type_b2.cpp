// Type B2 (Section 4.5) against the brute-force reference (tests/b_reference.hpp).
//
// A B2 rectangle has three side contacts and a corner contact on an edge e. The reference
// lists it once per side contact on top, in one of six placements; they form two families
// closed under quarter turns, mirror images of each other (spec/03 3.10):
//   family 1: c=TR with the extra contact on the bottom (Fig. 5(b)), c=TL with it on the right, c=BL;
//   family 2: c=TR with it on the left, c=TL with it on the bottom, c=BR.
// The comparison is over all top vertices together, by rectangle: the side contacts, e, the
// orientation modulo a quarter turn (t) and the exact area.
#include "b_reference.hpp"
#include "compare_family_maxima.hpp"
#include "choi/mirror.hpp"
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
    if (!ok && ++failures <= 30) std::cerr << "FAILED: " << what << "\n";
    return ok;
}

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

struct Rect {
    std::array<int, 3> sc;  // side contacts, sorted
    int edge;
    RealRoot t, area;
    bool endpoint;
    std::string how;  // pattern or kind, for messages
};
static bool less_rect(const Rect& x, const Rect& y) {
    if (std::tie(x.sc, x.edge) != std::tie(y.sc, y.edge)) return std::tie(x.sc, x.edge) < std::tie(y.sc, y.edge);
    return x.t < y.t;
}
static Rect make(std::array<int, 3> sc, int edge, const RealRoot& t, const RealRoot& area, bool endpoint, std::string how) {
    std::sort(sc.begin(), sc.end());
    return {sc, edge, t, area, endpoint, std::move(how)};
}
static std::string show(const Rect& x) {
    return "{sc " + std::to_string(x.sc[0]) + " " + std::to_string(x.sc[1]) + " " + std::to_string(x.sc[2]) + ", e " +
           std::to_string(x.edge) + ", t " + std::to_string(x.t.approx()) + ", area " + std::to_string(x.area.approx()) +
           (x.endpoint ? ", end" : "") + ", " + x.how + "}";
}

static void compare_modes(const choi::EventMap& M, int u, const choi::TypeB2& B, const std::string& where) {
    const choi::TypeB2 recomputed(M, u, /*recompute=*/true);
    const auto id = [](const auto& m) { return std::make_tuple(m.kind, m.u, m.left, m.bottom, m.right, m.edge); };
    check(same_family_maxima(B.maxima(), recomputed.maxima(), id),
          where + " u " + std::to_string(u) + ": incremental and recomputed maxima differ");
}

int main(int argc, char** argv) {
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 3;
    const auto t0 = std::chrono::steady_clock::now();
    long rotations = 0, matched = 0, handovers = 0, ref_total = 0, missed_end = 0, missed_interior = 0;
    const bref::Pattern patterns[] = {bref::Pattern::B2_TR_B, bref::Pattern::B2_TL_R, bref::Pattern::B2_BL,
                                      bref::Pattern::B2_TR_L, bref::Pattern::B2_TL_B, bref::Pattern::B2_BR};
    for (int s = 0; s < polygons; ++s) {
        const auto ring = s % 3 == 1 ? prs_test::star(12, 200 + s, 0.05) : notched(1 + (s / 3) % 2, 200 + s);
        const prs::SimplePolygon P(ring);
        const choi::EventMap M(P);
        const bref::Reference R(P);
        const std::string where = "polygon " + std::to_string(s);
        std::vector<Rect> ours, ref;
        for (int u = 0; u < P.size(); ++u) {
            if (!P.is_reflex(u)) continue;
            for (const auto pat : patterns)
                for (const auto& Z : R.determining_sets(u, pat)) {
                    std::array<int, 3> sc{};
                    int k = 0;
                    for (int w : {Z.top, Z.left, Z.bottom, Z.right})
                        if (w >= 0) sc[static_cast<size_t>(k++)] = w;
                    for (const auto& m : R.local_maxima(Z)) ref.push_back(make(sc, Z.edge, m.th.t, m.area, m.endpoint, bref::name(pat)));
                }
            if (!choi::DoubleStaircase::tangent_range(P, u)) continue;
            try {
                const choi::TypeB2 B(M, u);
                compare_modes(M, u, B, where);
                ++rotations;
                for (const auto& m : B.maxima()) {
                    const std::array<int, 3> sc = m.kind == 2 ? std::array<int, 3>{m.u, m.left, m.bottom}
                                                              : std::array<int, 3>{m.u, m.bottom, m.right};
                    ours.push_back(make(sc, m.edge, m.th.t, m.area, m.endpoint, "kind " + std::to_string(m.kind) + " top " + std::to_string(m.u)));
                }
            } catch (const std::exception& e) {
                check(false, where + " u " + std::to_string(u) + ": " + e.what());
            }
        }
        // The mirror family: the same procedure on the mirror image of P, mapped back.
        {
            const choi::Mirror Mi(P);
            const prs::SimplePolygon& PM = Mi.polygon();
            const choi::EventMap MM(PM);
            for (int u = 0; u < PM.size(); ++u) {
                if (!PM.is_reflex(u) || !choi::DoubleStaircase::tangent_range(PM, u)) continue;
                try {
                    const choi::TypeB2 B(MM, u);
                    compare_modes(MM, u, B, where + " mirror");
                    ++rotations;
                    for (const auto& m : B.maxima()) {
                        auto o = [&](int w) { return Mi.vertex_to_original(w); };
                        const std::array<int, 3> sc = m.kind == 2 ? std::array<int, 3>{o(m.u), o(m.left), o(m.bottom)}
                                                                  : std::array<int, 3>{o(m.u), o(m.bottom), o(m.right)};
                        ours.push_back(make(sc, Mi.edge_to_original(m.edge), choi::Mirror::t_to_original(m.th.t), m.area,
                                            m.endpoint, "mirror kind " + std::to_string(m.kind) + " top " + std::to_string(o(m.u))));
                    }
                } catch (const std::exception& e) {
                    check(false, where + " mirror u " + std::to_string(u) + ": " + e.what());
                }
            }
        }
        auto dedup = [](std::vector<Rect>& v) {
            std::sort(v.begin(), v.end(), less_rect);
            v.erase(std::unique(v.begin(), v.end(), [](const Rect& x, const Rect& y) { return !less_rect(x, y) && !less_rect(y, x); }), v.end());
        };
        dedup(ref);
        dedup(ours);
        ref_total += static_cast<long>(ref.size());
        std::map<std::pair<std::array<int, 3>, int>, RealRoot> best;
        for (const auto& r : ref) {
            const auto k = std::make_pair(r.sc, r.edge);
            if (!best.count(k) || r.area > best[k]) best[k] = r.area;
        }
        size_t i = 0, j = 0;
        while (i < ours.size() || j < ref.size()) {
            if (j == ref.size() || (i < ours.size() && less_rect(ours[i], ref[j]))) {
                const Rect& x = ours[i++];
                const auto k = std::make_pair(x.sc, x.edge);
                const bool ok = x.endpoint && best.count(k) && x.area <= best[k];
                handovers += ok;
                check(ok, where + ": found but not in the reference " + show(x));
            } else if (i == ours.size() || less_rect(ref[j], ours[i])) {
                const Rect& x = ref[j++];
                ++(x.endpoint ? missed_end : missed_interior);
                check(false, where + ": in the reference but not found " + show(x));
            } else {
                check(ours[i].area == ref[j].area, where + ": area differs " + show(ours[i]) + " vs " + show(ref[j]));
                ++matched, ++i, ++j;
            }
        }
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "rotations " << rotations << ", reference B2 local maxima (both families) " << ref_total << ": matched " << matched
              << ", missed interval ends " << missed_end << ", missed interior " << missed_interior << "; hand-over ends found "
              << handovers << "; " << secs << " s\n";
    std::cout << "test_type_b2: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
