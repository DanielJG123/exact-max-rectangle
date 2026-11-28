// The brute-force reference for type B (b_reference.hpp), checked against things it
// does not use:
// - sampling: at rational orientations in every chart, feasibility of Gamma_theta(Z)
//   agrees with an independent containment test (the four sides of the rectangle, in
//   world coordinates, inside P by pedestrian-ray-shooting's segment_inside), and the
//   area of every feasible sample is at most the largest local maximum reported for Z;
// - near each interior local maximum, feasible rational orientations on both sides have
//   a smaller area;
// - a quarter turn of P leaves every local maximum unchanged (same DS, same area);
// - the mirror image of P gives the same largest areas, with left and right swapped.
#include "b_reference.hpp"
#include "polygons.hpp"
#include "prs/ray_shooter.hpp"
#include "notched_ring.hpp"

#include <chrono>
#include <iostream>
#include <map>
#include <set>
#include <random>
#include <tuple>

using bref::DS;
using bref::Pattern;
using choi::Rational;
using choi::RealRoot;

static long failures = 0, checks = 0;
static const bref::Reference* current_ref = nullptr;
static bool check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 20) std::cerr << "FAILED: " << what << "\n";
    return ok;
}

// The k-th sample orientation, k^2 / 16 + 1 / 997, in canonical form. gmpxx does not reduce
// a quotient built from two integers, and GMP's comparisons need canonical operands; an
// unreduced sample made exact comparisons fail spuriously in test_pattern_reference
// (spec/07 7.3).
static Rational sample_t(int k) {
    Rational t = Rational(k * k, 16) + Rational(1, 997);
    t.canonicalize();
    return t;
}
// Regression: every sample used is canonical.
static void check_samples_canonical() {
    for (int k = 0; k < 24; ++k) {
        const Rational t = sample_t(k);
        Rational c = t;
        c.canonicalize();
        check(t.get_num() == c.get_num() && t.get_den() == c.get_den(), "sample " + std::to_string(k) + " is not canonical");
    }
}

static std::string show(const DS& Z) {
    return std::string(bref::name(Z.pattern)) + " {u " + std::to_string(Z.top) + ", L " + std::to_string(Z.left) +
           ", B " + std::to_string(Z.bottom) + ", R " + std::to_string(Z.right) + ", e " + std::to_string(Z.edge) +
           ", shape " + std::to_string(static_cast<int>(Z.shape)) + "}";
}

// A square with m V-shaped notches on each side, pointing inwards; the tip of each notch
// is a reflex vertex. Rectangles touching notches on all four sides are of type B1, and
// every B2 and B3 placement occurs. Jittered for general position.
// The portable notched square (tests/notched_ring.hpp): the same polygon on every platform
// (review 5; std::uniform_real_distribution and argument order are implementation-defined).
using choi_test::notched;

// World point of local coordinates (X, Y) in chart q at t: undo the scaled rotation, then
// the quarter turns.
static prs::Point to_world(const Rational& X, const Rational& Y, int q, const Rational& t) {
    const Rational s = 1 + t * t;
    Rational x = (X - t * Y) / s, y = (Y + t * X) / s;
    for (int k = 0; k < q; ++k) {  // inverse of (x, y) -> (y, -x)
        Rational nx = -y, ny = x;
        x = nx;
        y = ny;
    }
    return prs::Point(x, y);
}

// Feasibility of Gamma_theta(Z) by other means than the reference: the contacts in
// local coordinates (and the cc exactly on the closed edge e), then the four sides in
// world coordinates inside P by ray shooting.
// The box [L, R] x [B, T] in chart q at t, with the contacts of Z and its free corner
// (0 BL, 1 BR, 2 TL, 3 TR, or -1) on e.
static bool independent_box(const prs::SimplePolygon& P, const prs::RayShooter& shooter, const DS& Z, int q,
                            const Rational& t, const std::optional<Rational>& Lx, const std::optional<Rational>& Bx,
                            const std::optional<Rational>& Rx, const std::optional<Rational>& Tx, int c) {
    if (!(Lx && Bx && Rx && Tx && *Lx < *Rx && *Bx < *Tx)) return false;
    auto loc = [&](int w) { return choi::local_coordinates(P.vertex(w), q, t); };
    if (Z.top >= 0 && !(*Lx < loc(Z.top).x && loc(Z.top).x < *Rx)) return false;
    if (Z.bottom >= 0 && !(*Lx < loc(Z.bottom).x && loc(Z.bottom).x < *Rx)) return false;
    if (Z.left >= 0 && !(*Bx < loc(Z.left).y && loc(Z.left).y < *Tx)) return false;
    if (Z.right >= 0 && !(*Bx < loc(Z.right).y && loc(Z.right).y < *Tx)) return false;
    if (Z.edge >= 0) {  // the free corner on the closed edge e
        const Rational cx = (c == 0 || c == 2) ? *Lx : *Rx, cy = (c == 0 || c == 1) ? *Bx : *Tx;
        const auto a = loc(Z.edge), b = loc(P.next(Z.edge));
        if ((b.x - a.x) * (cy - a.y) - (b.y - a.y) * (cx - a.x) != 0) return false;  // on the line
        if ((cx - a.x) * (b.x - a.x) + (cy - a.y) * (b.y - a.y) < 0) return false;
        if ((cx - b.x) * (a.x - b.x) + (cy - b.y) * (a.y - b.y) < 0) return false;
    }
    const prs::Point w[4] = {to_world(*Lx, *Bx, q, t), to_world(*Rx, *Bx, q, t), to_world(*Rx, *Tx, q, t),
                             to_world(*Lx, *Tx, q, t)};
    for (int i = 0; i < 4; ++i) {
        try {
            if (!shooter.segment_inside(w[i], w[(i + 1) % 4])) return false;
        } catch (const std::invalid_argument&) {  // a corner outside P
            return false;
        }
    }
    return true;
}

static bool independent(const prs::SimplePolygon& P, const prs::RayShooter& shooter, const DS& Z, int q,
                        const Rational& t) {
    const auto r = current_ref->rectangle(Z, q);
    const int c = r.cc_corner >= 0 ? r.cc_corner : Z.edge < 0 ? -1 : (Z.pattern == Pattern::B3_TR ? 0 : 1);
    return independent_box(P, shooter, Z, q, t, bref::eval(r.L, t), bref::eval(r.B, t), bref::eval(r.R, t),
                           bref::eval(r.T, t), c);
}

struct Result {
    std::map<std::pair<int, int>, std::optional<RealRoot>> best;  // (u, pattern) -> largest area
    std::map<std::pair<int, int>, std::vector<std::pair<DS, RealRoot>>> maxima;
    long ds = 0, local_max = 0;
};

static Result run(const prs::SimplePolygon& P, bool sample, const std::string& name, bool prune = true) {
    const bref::Reference ref(P, prune);
    current_ref = &ref;
    const prs::RayShooter shooter(P.vertices());
    Result res;
    const int n = P.size();
    for (int u = 0; u < n; ++u) {
        if (!P.is_reflex(u)) continue;
        for (int pi = 0; pi < bref::NumPatterns; ++pi) {
            const Pattern pat = static_cast<Pattern>(pi);
            auto& best = res.best[{u, pi}];
            auto& mx = res.maxima[{u, pi}];
            std::map<std::tuple<int, int, int>, std::optional<RealRoot>> b3best;  // (L, R, e) -> best over shapes
            for (const DS& Z : ref.determining_sets(u, pat)) {
                ++res.ds;
                const auto L = ref.local_maxima(Z);
                std::optional<RealRoot> zbest;
                for (const auto& m : L) {
                    ++res.local_max;
                    mx.emplace_back(Z, m.area);
                    if (!zbest || m.area > *zbest) zbest = m.area;
                }
                if (zbest && (!best || *zbest > *best)) best = zbest;
                if (bref::type_of(pat) == 3) {
                    auto& gb = b3best[{Z.left, Z.right, Z.edge}];
                    if (zbest && (!gb || *zbest > *gb)) gb = zbest;
                }
                if (!sample) continue;
                const std::string where = name + " " + show(Z);
                // Sampling against the independent containment test.
                for (int q = 0; q < 4; ++q)
                    for (int k = 0; k < 24; ++k) {
                        const Rational t = sample_t(k);
                        const bool f = ref.feasible_at(Z, q, t);
                        const auto r = ref.rectangle(Z, q);
                        const auto Lx = bref::eval(r.L, t), Bx = bref::eval(r.B, t), Rx = bref::eval(r.R, t),
                                   Tx = bref::eval(r.T, t);
                        const bool g = independent(P, shooter, Z, q, t);
                        if (!check(f == g, where + ": feasibility at q " + std::to_string(q) + ", t " + t.get_str() +
                                               (f ? " (reference only)" : " (ray shooting only)")))
                            continue;
                        if (f) {
                            const Rational a = *bref::eval(ref.area(Z, q), t);
                            // The area again, from the world corners: |c1 - c0|^2 |c3 - c0|^2 = area^2.
                            const prs::Point c0 = to_world(*Lx, *Bx, q, t), c1 = to_world(*Rx, *Bx, q, t),
                                             c3 = to_world(*Lx, *Tx, q, t);
                            auto d2 = [](const prs::Point& x, const prs::Point& y) {
                                return Rational((x.x - y.x) * (x.x - y.x) + (x.y - y.y) * (x.y - y.y));
                            };
                            check(d2(c1, c0) * d2(c3, c0) == a * a, where + ": area differs from the world rectangle's");
                            check(zbest && !(RealRoot(a) > *zbest),
                                  where + ": a feasible sample is larger than every local maximum");
                        }
                    }
                // Each local maximum is in the closure of the feasible set: next to it,
                // feasible orientations (on both sides for a critical point, on at least one
                // for an endpoint), by the independent test.
                for (const auto& m : L) {
                    const int q = m.th.quadrant();
                    const RealRoot& ts = m.th.t;
                    const double d = ts.approx();
                    const Rational hi = choi::rational_between(ts, RealRoot(Rational(d + 1e-9)));
                    int sides = independent(P, shooter, Z, q, hi) ? 1 : 0;
                    if (ts == RealRoot(Rational(0))) {  // before: the end of the previous chart
                        sides += independent(P, shooter, Z, (q + 3) % 4, Rational(1000000000)) ? 1 : 0;
                    } else {
                        Rational lb(std::max(0.0, d - 1e-9));
                        if (!(RealRoot(lb) < ts)) lb = 0;
                        sides += independent(P, shooter, Z, q, choi::rational_between(RealRoot(lb), ts)) ? 1 : 0;
                    }
                    // A singleton (issue #42) has no feasible orientation next to it.
                    check(sides >= (m.singleton ? 0 : m.endpoint ? 1 : 2), where + ": a local maximum is not next to feasible orientations");
                }
                // Near each interior maximum the area is smaller.
                for (const auto& m : L) {
                    if (m.endpoint) continue;
                    const int q = m.th.quadrant();
                    const RealRoot& ts = m.th.t;
                    if (ts == RealRoot(Rational(0))) continue;  // at a chart boundary
                    const double d = ts.approx();
                    Rational lo_bound(std::max(0.0, d - 1e-3));
                    if (!(RealRoot(lo_bound) < ts)) lo_bound = 0;
                    const Rational hi_bound(d + 1e-3);
                    for (const Rational& t : {choi::rational_between(RealRoot(lo_bound), ts),
                                              choi::rational_between(ts, RealRoot(hi_bound))}) {
                        if (!ref.feasible_at(Z, q, t)) continue;
                        const Rational a = *bref::eval(ref.area(Z, q), t);
                        check(!(RealRoot(a) > m.area), where + ": a local maximum is beaten next to it");
                    }
                }
            }
            // B3 without the reference's corner: at each sample, the best corner on e is
            // found directly (the area is a quadratic along e; its vertex if concave and on
            // e, else the better endpoint), and if that rectangle is feasible its area must
            // not exceed the reference's best over the shapes.
            if (sample && bref::type_of(pat) == 3)
                for (const auto& [key, gbest] : b3best) {
                    const auto [lv, rv, e] = key;
                    const bool tr = pat == Pattern::B3_TR;
                    const DS Z{pat, u, lv, -1, rv, e};
                    for (int q = 0; q < 4; ++q)
                        for (int k = 0; k < 24; ++k) {
                            const Rational t = sample_t(k);
                            auto loc = [&](int w) { return choi::local_coordinates(P.vertex(w), q, t); };
                            const Rational T = loc(u).y, S = loc(tr ? rv : lv).x;  // top, vertical side
                            const auto a = loc(e), b = loc(P.next(e));
                            // Corner c(s) = a + s (b - a); area(s) = sgn * (S - cx)(T - cy).
                            const Rational dx = b.x - a.x, dy = b.y - a.y, sg = tr ? 1 : -1;
                            auto area_at = [&](const Rational& s0) -> Rational {
                                return sg * (S - (a.x + s0 * dx)) * (T - (a.y + s0 * dy));
                            };
                            std::vector<Rational> cand{Rational(0), Rational(1)};
                            const Rational c2 = sg * dx * dy;  // coefficient of s^2
                            if (c2 < 0) {
                                const Rational c1 = sg * (-dx * (T - a.y) - dy * (S - a.x));
                                const Rational sv = -c1 / (2 * c2);
                                if (sv > 0 && sv < 1) cand.push_back(sv);
                            }
                            std::optional<Rational> bestA;
                            for (const Rational& s0 : cand) {
                                const Rational cx = a.x + s0 * dx, cy = a.y + s0 * dy;
                                const auto L = tr ? std::optional<Rational>(cx) : std::optional<Rational>(S);
                                const auto R = tr ? std::optional<Rational>(S) : std::optional<Rational>(cx);
                                if (!independent_box(P, shooter, Z, q, t, L, cy, R, T, tr ? 0 : 1)) continue;
                                const Rational A = area_at(s0) / (1 + t * t);
                                if (!bestA || A > *bestA) bestA = A;
                            }
                            if (bestA)
                                check(gbest && !(RealRoot(*bestA) > *gbest),
                                      name + " " + bref::name(pat) + " u " + std::to_string(u) + " e " +
                                          std::to_string(e) + ": the best corner on e beats the reference");
                        }
                }
        }
    }
    return res;
}

int main(int argc, char** argv) {
    check_samples_canonical();
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 3;
    const int only_polygon = argc > 2 ? std::atoi(argv[2]) : -1;  // the suite runs one per entry
    const auto t0 = std::chrono::steady_clock::now();
    // Without visibility pruning (issue #44), on a comb (its teeth hide each other, so pruning
    // removes sets): the same maxima, so pruning by production visibility hides nothing.
    if (only_polygon <= 0) {
        const prs::SimplePolygon C(prs_test::comb(3, 600));
        const Result Ap = run(C, false, "comb pruned"), U = run(C, false, "comb unpruned", false);
        long extra = 0, lost = 0;
        for (const auto& [k, v] : U.maxima) {
            std::set<std::pair<DS, RealRoot>> pr, up(v.begin(), v.end());
            if (const auto it = Ap.maxima.find(k); it != Ap.maxima.end()) pr.insert(it->second.begin(), it->second.end());
            for (const auto& x : up) extra += !pr.count(x);
            for (const auto& x : pr) lost += !up.count(x);
        }
        std::cout << "comb(3, 600), n " << C.size() << ": unpruned " << U.ds << " DSs, pruned " << Ap.ds << "; maxima only unpruned "
                  << extra << ", only pruned " << lost << " (of " << U.local_max << ")" << std::endl;
        check(U.ds > Ap.ds, "comb: visibility pruning removes no set (the comparison is vacuous)");
        check(extra == 0 && lost == 0, "comb: the unpruned reference finds different maxima");
    }
    long ds = 0, lm = 0;
    std::map<int, long> found;  // pattern -> number of (u, pattern) with a feasible DS
    for (int s = 0; s < polygons; ++s) {
        if (only_polygon >= 0 && s != only_polygon) continue;
        // Three by default (about a minute each); from the fourth on, notched squares
        // with two notches per side (28 vertices), much slower.
        const auto ring = s >= 3       ? notched(2, 200 + s)
                        : s % 3 == 1 ? prs_test::star(12, 200 + s, 0.05)
                                     : notched(1, 200 + s);
        const std::string name = "polygon " + std::to_string(s);
        const prs::SimplePolygon P(ring);
        const int n = P.size();
        const Result A = run(P, true, name);
        ds += A.ds;
        lm += A.local_max;
        for (const auto& [k, b] : A.best)
            if (b) ++found[k.second];
        // Quarter turn: (x, y) -> (-y, x), exact, same indices and orientation.
        std::vector<prs::Point> rot;
        for (const auto& p : P.vertices()) rot.emplace_back(-p.y, p.x);
        const prs::SimplePolygon Pr(rot);
        const Result Br = run(Pr, false, name + " turned");
        for (const auto& [k, v] : A.maxima) {
            auto a = v, b = Br.maxima.at(k);
            auto less = [](const std::pair<DS, RealRoot>& x, const std::pair<DS, RealRoot>& y) {
                return x.first < y.first || (x.first == y.first && x.second < y.second);
            };
            std::sort(a.begin(), a.end(), less);
            std::sort(b.begin(), b.end(), less);
            bool same = a.size() == b.size();
            for (size_t i = 0; same && i < a.size(); ++i) same = a[i].first == b[i].first && a[i].second == b[i].second;
            check(same, name + ": quarter turn changes the local maxima of u " + std::to_string(k.first) + ", " +
                            bref::name(static_cast<Pattern>(k.second)));
        }
        // Mirror image: (x, y) -> (-x, y). The ring becomes clockwise and is stored reversed,
        // so stored vertex i is the mirror of vertex n - 1 - i. Left and right swap.
        std::vector<prs::Point> mir;
        for (const auto& p : P.vertices()) mir.emplace_back(-p.x, p.y);
        const prs::SimplePolygon Pm(mir);
        const Result Bm = run(Pm, false, name + " mirrored");
        auto partner = [](Pattern p) {
            switch (p) {
                case Pattern::B2_TR_B: return Pattern::B2_TL_B;
                case Pattern::B2_TL_B: return Pattern::B2_TR_B;
                case Pattern::B2_TR_L: return Pattern::B2_TL_R;
                case Pattern::B2_TL_R: return Pattern::B2_TR_L;
                case Pattern::B2_BR: return Pattern::B2_BL;
                case Pattern::B2_BL: return Pattern::B2_BR;
                case Pattern::B3_TR: return Pattern::B3_TL;
                case Pattern::B3_TL: return Pattern::B3_TR;
                default: return p;
            }
        };
        for (const auto& [k, b] : A.best) {
            const auto& m = Bm.best.at({n - 1 - k.first, static_cast<int>(partner(static_cast<Pattern>(k.second)))});
            check(b.has_value() == m.has_value() && (!b || *b == *m),
                  name + ": mirror image changes the largest area of u " + std::to_string(k.first) + ", " +
                      bref::name(static_cast<Pattern>(k.second)));
        }
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "determining sets " << ds << ", local maxima " << lm << ", " << secs << " s\n";
    std::cout << "(u, pattern) with a feasible rectangle:";
    for (int p = 0; p < bref::NumPatterns; ++p) std::cout << " " << bref::name(static_cast<Pattern>(p)) << " " << found[p] << ";";
    std::cout << "\ntest_b_reference: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
