// Independent witness for the staircase: the staircase S_theta(u) is the boundary of the set
// of corners p (lower-left of u) for which the axis-parallel rectangle with corners u and p
// lies in P. That set is closed under moving p towards u, so a point p on the true boundary
// has the rectangle to p + (d, d) inside P and the rectangle to p - (d, d) not inside, for
// small d. "Inside" is tested here directly: no polygon edge meets the open rectangle (the
// quadrant at u is known to start inside P). This shares no code with staircase() or the
// traversal beyond the local coordinate map.
//
// Samples: the midpoint of every piece of each staircase. Run over the corpus of
// test_staircase_traversal (rational angles), for the exact sweep and for the traversal.
#include "choi/algebraic.hpp"
#include "choi/staircase_traversal.hpp"
#include "polygons.hpp"
#include "prs/visibility.hpp"

#include <iostream>
#include <cstdlib>
#include <memory>
#include <random>

using choi::Rational;
using LP = choi::LocalPoint<Rational>;

static std::vector<LP> polyline(const std::vector<choi::StaircaseNode<Rational>>& nodes) {
    std::vector<LP> out;
    for (const auto& n : nodes) {
        if (!out.empty() && n.p.x == out.back().x && n.p.y == out.back().y) continue;
        while (out.size() >= 2) {
            const auto& a = out[out.size() - 2];
            const auto& b = out.back();
            if (sgn(Rational((b.x - a.x) * (n.p.y - a.y) - (b.y - a.y) * (n.p.x - a.x))) != 0) break;
            out.pop_back();
        }
        out.push_back(n.p);
    }
    return out;
}

// Does segment a-b meet the open box (x0, x1) x (y0, y1)?
static bool meets_open_box(const LP& a, const LP& b, const Rational& x0, const Rational& x1, const Rational& y0,
                           const Rational& y1) {
    Rational lo = -1, hi = 2;  // the open parameter interval, intersected with [0, 1] below
    auto axis = [&](const Rational& p, const Rational& d, const Rational& m0, const Rational& m1) {
        if (d == 0) {
            if (!(m0 < p && p < m1)) hi = lo;  // empty
            return;
        }
        Rational s = (m0 - p) / d, e = (m1 - p) / d;
        if (s > e) std::swap(s, e);
        if (s > lo) lo = s;
        if (e < hi) hi = e;
    };
    axis(a.x, b.x - a.x, x0, x1);
    axis(a.y, b.y - a.y, y0, y1);
    return lo < hi && lo < 1 && hi > 0;
}

struct Witness {
    const std::vector<LP>& V;
    LP U;
    bool inside(const LP& p) const {  // rectangle u..p inside P
        if (!(p.x < U.x && p.y < U.y)) return true;
        for (size_t i = 0; i < V.size(); ++i)
            if (meets_open_box(V[i], V[(i + 1) % V.size()], p.x, U.x, p.y, U.y)) return false;
        return true;
    }
    // Number of piece midpoints where the polyline is too generous / too cautious.
    std::pair<int, int> judge(const std::vector<LP>& F, const Rational& d) const {
        int generous = 0, cautious = 0;
        for (size_t i = 0; i + 1 < F.size(); ++i) {
            const LP m{(F[i].x + F[i + 1].x) / 2, (F[i].y + F[i + 1].y) / 2};
            if (!inside(LP{m.x + d, m.y + d})) ++generous;
            if (inside(LP{m.x - d, m.y - d})) ++cautious;
        }
        return {generous, cautious};
    }
};

static const char* names[3] = {"end-only", "direction-aware", "visible-chain end-only"};

int main() {
    // Same corpus and random stream as test_staircase_traversal.
    std::mt19937_64 g(31);
    std::vector<choi::RealRoot> roots;
    while (roots.size() < 8) {
        std::vector<Rational> c{Rational(-static_cast<int>(2 + g() % 9)), Rational(static_cast<int>(g() % 5)), Rational(1)};
        for (auto& r : choi::RealRoot::real_roots(c))
            if (!r.is_rational() && r > choi::RealRoot(Rational(0))) roots.push_back(r);
    }
    long staircases = 0, sweep_bad = 0, mismatches[3] = {0, 0, 0}, trav_bad[3] = {0, 0, 0}, vis_ref_differs = 0, vis_failed = 0;
    const int polygons = std::getenv("WITNESS_POLYGONS") ? std::atoi(std::getenv("WITNESS_POLYGONS")) : 240;
    for (int s = 0; s < polygons; ++s) {
        const auto ring = s % 3 == 0 ? prs_test::star(8 + s % 60, s, 0.05)
                        : s % 3 == 1 ? prs_test::comb(1 + s % 9, s)
                                     : prs_test::spiral(2 + s % 14, s);
        const prs::SimplePolygon P(ring);
        for (int q = 0; q < 4; ++q) {
            const Rational t(static_cast<int>(g() % 400), 97);
            std::vector<LP> V;
            for (int i = 0; i < P.size(); ++i) V.push_back(choi::local_coordinates(P.vertex(i), q, t));
            for (int u = 0; u < P.size(); ++u) {
                if (!P.is_reflex(u)) continue;
                choi::Staircase<Rational> S;
                try {
                    S = choi::staircase_by_sweep(P, u, q, t);
                } catch (const prs::DegenerateInput&) {
                    continue;
                }
                ++staircases;
                const Witness W{V, choi::local_coordinates(P.vertex(u), q, t)};
                const auto A = polyline(S.nodes);
                Rational len = -1;  // shortest piece (L-infinity), to scale d below all features
                for (size_t i = 0; i + 1 < A.size(); ++i) {
                    Rational l = abs(A[i + 1].x - A[i].x);
                    if (abs(A[i + 1].y - A[i].y) > l) l = abs(A[i + 1].y - A[i].y);
                    if (len < 0 || l < len) len = l;
                }
                for (const Rational d : {len / 1000, len / 1000000000}) {
                    const auto [gen, cau] = W.judge(A, d);
                    if (gen + cau > 0) {
                        ++sweep_bad;
                        std::cout << "SWEEP fails witness: s=" << s << " q=" << q << " t=" << t << " u=" << u
                                  << " generous=" << gen << " cautious=" << cau << std::endl;
                    }
                }
                // Mode 2: the end-only traversal over the boundary of u's visibility polygon.
                std::unique_ptr<prs::SimplePolygon> Pv;
                choi::Staircase<Rational> Sv;
                try {
                    const auto vis = prs::visibility_from_vertex(P, u);
                    std::vector<prs::Point> ring{P.vertex(u)};
                    for (const auto& c : vis.chain)
                        if (!(c.p.x == ring.back().x && c.p.y == ring.back().y)) ring.push_back(c.p);
                    // Drop points in the middle of straight runs (the same polygon; u is reflex, so it stays at 0).
                    for (bool changed = true; changed;) {
                        changed = false;
                        for (size_t i = 1; i < ring.size(); ++i) {
                            const auto& a = ring[i - 1];
                            const auto& b = ring[i];
                            const auto& c = ring[(i + 1) % ring.size()];
                            if (sgn(Rational((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x))) == 0) {
                                ring.erase(ring.begin() + static_cast<long>(i));
                                changed = true;
                                break;
                            }
                        }
                    }
                    Pv = std::make_unique<prs::SimplePolygon>(ring);
                    Sv = choi::staircase_by_sweep(*Pv, 0, q, t);
                    if (polyline(Sv.nodes).size() != A.size()) ++vis_ref_differs;
                } catch (const std::exception& e) {
                    if (++vis_failed <= 3) std::cout << "visibility chain unusable: " << e.what() << std::endl;
                    Pv.reset();
                }
                for (int mode = 0; mode < 3; ++mode) {
                    std::vector<LP> B;
                    try {
                        if (mode < 2) B = polyline(choi::staircase_by_traversal(P, S, q, t, mode == 1));
                        else if (Pv) B = polyline(choi::staircase_by_traversal(*Pv, Sv, q, t, false));
                        else continue;
                    } catch (const std::exception&) {
                        ++mismatches[mode];
                        ++trav_bad[mode];
                        std::cout << "mode " << mode << " threw: s=" << s << " q=" << q << " u=" << u << std::endl;
                        continue;
                    }
                    bool same = A.size() == B.size();
                    for (size_t i = 0; same && i < A.size(); ++i) same = A[i].x == B[i].x && A[i].y == B[i].y;
                    if (same) continue;
                    ++mismatches[mode];
                    const auto [gen, cau] = W.judge(B, len / 1000000000);
                    if (gen + cau > 0) ++trav_bad[mode];
                    std::cout << names[mode] << " traversal differs: s=" << s
                              << " q=" << q << " t=" << t << " u=" << u << "  witness on traversal: generous=" << gen
                              << " cautious=" << cau << std::endl;
                }
            }
        }
    }
    std::cout << "staircases " << staircases << ", sweep failing witness " << sweep_bad << "\n";
    std::cout << "visibility chain: unusable " << vis_failed << ", its sweep differs from P's " << vis_ref_differs << std::endl;
    for (int mode = 0; mode < 3; ++mode)
        std::cout << names[mode] << " traversal: " << mismatches[mode]
                  << " differ from sweep, " << trav_bad[mode] << " of those fail the witness\n";
    return sweep_bad == 0 ? 0 : 1;
}
