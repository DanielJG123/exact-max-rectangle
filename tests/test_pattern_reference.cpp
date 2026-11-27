// The pattern reference (pattern_reference.hpp) for types C, D and E, and B as a
// cross-check, validated against things it does not use:
// - sampling: at rational orientations, feasibility agrees with an independent test
//   (contacts restated, each cc exactly on its closed edge, the four sides in world
//   coordinates inside P by pedestrian-ray-shooting); feasible samples' areas equal the
//   world rectangle's and never exceed the DS's largest local maximum;
// - every local maximum has feasible orientations next to it;
// - a quarter turn of P leaves every local maximum unchanged; the mirror image gives the
//   same largest areas with the placement mirrored;
// - for B1 to B3 the largest area per (u, subtype) equals b_reference.hpp's.
#include "b_reference.hpp"
#include "pattern_reference.hpp"
#include "polygons.hpp"
#include "prs/ray_shooter.hpp"

#include <chrono>
#include <iostream>
#include <map>
#include <random>

using choi::Rational;
using choi::RealRoot;
using pref::DS;
using pref::Pattern;

static long failures = 0, checks = 0;
static bool check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 20) std::cerr << "FAILED: " << what << "\n";
    return ok;
}

static prs_test::Ring notched(int m, unsigned seed) {  // as in test_b_reference.cpp
    std::mt19937_64 g(seed);
    std::uniform_real_distribution<double> jit(-0.03, 0.03), depth(0.15, 0.45);
    prs_test::Ring r;
    const double cx[4] = {-1, 1, 1, -1}, cy[4] = {-1, -1, 1, 1};
    for (int k = 0; k < 4; ++k) {
        const double ax = cx[k], ay = cy[k], bx = cx[(k + 1) % 4], by = cy[(k + 1) % 4];
        const double nx = -(by - ay) / 2, ny = (bx - ax) / 2;
        r.emplace_back(ax + jit(g), ay + jit(g));
        for (int j = 0; j < m; ++j) {
            const double s0 = (j + 0.25) / m, s1 = (j + 0.5) / m, s2 = (j + 0.75) / m, d = depth(g);
            r.emplace_back(ax + s0 * (bx - ax) + jit(g) / 3, ay + s0 * (by - ay) + jit(g) / 3);
            r.emplace_back(ax + s1 * (bx - ax) + d * nx + jit(g), ay + s1 * (by - ay) + d * ny + jit(g));
            r.emplace_back(ax + s2 * (bx - ax) + jit(g) / 3, ay + s2 * (by - ay) + jit(g) / 3);
        }
    }
    return r;
}

static bool independent(const pref::Reference& ref, const prs::RayShooter& shooter, const DS& Z, int q,
                        const Rational& t) {
    const prs::SimplePolygon& P = ref.polygon();
    const auto r = ref.rectangle(Z, q);
    if (!r.ok) return false;
    std::optional<Rational> s[4];
    for (int j = 0; j < 4; ++j)
        if (!(s[j] = pref::eval(r.S[j], t))) return false;
    const Rational &T = *s[pref::T], &R = *s[pref::R], &B = *s[pref::B], &L = *s[pref::L];
    if (!(L < R && B < T)) return false;
    auto loc = [&](int w) { return choi::local_coordinates(P.vertex(w), q, t); };
    for (int side = 0; side < 4; ++side) {
        if (Z.sc[side] < 0) continue;
        const auto a = loc(Z.sc[side]);
        // The vertex is on the side's line, strictly between its ends.
        if (side == pref::T || side == pref::B) {
            if (a.y != *s[side] || !(L < a.x && a.x < R)) return false;
        } else if (a.x != *s[side] || !(B < a.y && a.y < T)) {
            return false;
        }
    }
    for (int c = 0; c < 4; ++c) {
        if (Z.cc[c] < 0) continue;
        const auto [vs, hs] = pref::corner_sides(c);
        const Rational cx = *s[vs], cy = *s[hs];
        const auto a = loc(Z.cc[c]), b = loc(P.next(Z.cc[c]));
        if ((b.x - a.x) * (cy - a.y) - (b.y - a.y) * (cx - a.x) != 0) return false;
        if ((cx - a.x) * (b.x - a.x) + (cy - a.y) * (b.y - a.y) < 0) return false;
        if ((cx - b.x) * (a.x - b.x) + (cy - b.y) * (a.y - b.y) < 0) return false;
    }
    const prs::Point w[4] = {choi::world_of(L, B, q, t), choi::world_of(R, B, q, t), choi::world_of(R, T, q, t),
                             choi::world_of(L, T, q, t)};
    for (int i = 0; i < 4; ++i) {
        try {
            if (!shooter.segment_inside(w[i], w[(i + 1) % 4])) return false;
        } catch (const std::invalid_argument&) {
            return false;
        }
    }
    return true;
}

struct Result {
    std::map<std::pair<int, Pattern>, std::vector<std::pair<DS, RealRoot>>> maxima;  // (u, placement)
    std::map<std::pair<int, Pattern>, std::optional<RealRoot>> best;
    std::map<std::pair<int, std::string>, std::optional<RealRoot>> best_subtype;  // (u, subtype)
    long ds = 0, lm = 0;
};

static Result run(const prs::SimplePolygon& P, bool sample, const std::string& name, const std::set<std::string>& only) {
    const pref::Reference ref(P);
    const prs::RayShooter shooter(P.vertices());
    Result res;
    for (int u = 0; u < P.size(); ++u) {
        if (!P.is_reflex(u)) continue;
        for (const Pattern& base : pref::canonical_subtypes()) {
            if (!only.count(base.subtype)) continue;
            for (const Pattern& pl : pref::placements(base)) {
                auto& best = res.best[{u, pl}];
                auto& mx = res.maxima[{u, pl}];
                auto& bs = res.best_subtype[{u, pl.subtype}];
                for (const DS& Z : ref.determining_sets(u, pl)) {
                    ++res.ds;
                    const auto L = ref.local_maxima(Z);
                    std::optional<RealRoot> zbest;
                    for (const auto& m : L) {
                        ++res.lm;
                        mx.emplace_back(Z, m.area);
                        if (!zbest || m.area > *zbest) zbest = m.area;
                    }
                    if (zbest && (!best || *zbest > *best)) best = zbest;
                    if (zbest && (!bs || *zbest > *bs)) bs = zbest;
                    if (!sample) continue;
                    const std::string where = name + " u " + std::to_string(u) + " " + pl.str();
                    for (int q = 0; q < 4; ++q) {
                        const auto r = ref.rectangle(Z, q);
                        for (int k = 0; k < 16; ++k) {
                            const Rational t = Rational(k * k, 9) + Rational(1, 997);
                            const bool f = ref.feasible_at(Z, r, q, t), g = independent(ref, shooter, Z, q, t);
                            if (!check(f == g, where + ": feasibility differs at q " + std::to_string(q) + " t " + t.get_str()))
                                continue;
                            if (!f) continue;
                            const Rational a = *pref::eval(ref.area(r), t);
                            std::optional<Rational> s[4];
                            for (int j = 0; j < 4; ++j) s[j] = pref::eval(r.S[j], t);
                            const prs::Point c0 = choi::world_of(*s[pref::L], *s[pref::B], q, t),
                                             c1 = choi::world_of(*s[pref::R], *s[pref::B], q, t),
                                             c3 = choi::world_of(*s[pref::L], *s[pref::T], q, t);
                            auto d2 = [](const prs::Point& x, const prs::Point& y) {
                                return Rational((x.x - y.x) * (x.x - y.x) + (x.y - y.y) * (x.y - y.y));
                            };
                            check(d2(c1, c0) * d2(c3, c0) == a * a, where + ": area differs from the world rectangle's");
                            check(zbest && !(RealRoot(a) > *zbest), where + ": a feasible sample beats every maximum");
                        }
                    }
                    for (const auto& m : L) {
                        const int q = m.th.quadrant();
                        const RealRoot& ts = m.th.t;
                        const double d = ts.approx();
                        int sides = independent(ref, shooter, Z, q, choi::rational_between(ts, RealRoot(Rational(d + 1e-9)))) ? 1 : 0;
                        if (ts == RealRoot(Rational(0))) {
                            sides += independent(ref, shooter, Z, (q + 3) % 4, Rational(1000000000)) ? 1 : 0;
                        } else {
                            Rational lb(std::max(0.0, d - 1e-9));
                            if (!(RealRoot(lb) < ts)) lb = 0;
                            sides += independent(ref, shooter, Z, q, choi::rational_between(RealRoot(lb), ts)) ? 1 : 0;
                        }
                        check(sides >= (m.endpoint ? 1 : 2), where + ": a local maximum is not next to feasible orientations");
                    }
                }
            }
        }
    }
    return res;
}

int main(int argc, char** argv) {
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 2;
    const std::set<std::string> cde{"C1", "C2", "C3", "D1", "D2", "E1", "E2", "E3"}, b{"B1", "B2", "B3"};
    const auto t0 = std::chrono::steady_clock::now();
    long ds = 0, lm = 0;
    std::map<std::string, long> feasible;  // subtype -> (u, placement) with a feasible rectangle
    std::map<std::string, long> placements_found;
    for (int s = 0; s < polygons; ++s) {
        const auto ring = s % 2 == 0 ? notched(1, 500 + s) : prs_test::star(10, 500 + s, 0.4);
        const std::string name = "polygon " + std::to_string(s);
        const prs::SimplePolygon P(ring);
        const int n = P.size();
        const Result A = run(P, true, name, cde);
        ds += A.ds;
        lm += A.lm;
        std::set<Pattern> seen;
        for (const auto& [k, v] : A.best)
            if (v) {
                ++feasible[k.second.subtype];
                seen.insert(k.second);
            }
        for (const auto& p : seen) ++placements_found[p.subtype];
        // Quarter turn.
        std::vector<prs::Point> rot;
        for (const auto& p : P.vertices()) rot.emplace_back(-p.y, p.x);
        const prs::SimplePolygon Pr(rot);
        const Result Br = run(Pr, false, name + " turned", cde);
        for (const auto& [k, v] : A.maxima) {
            auto a = v, c = Br.maxima.at(k);
            auto less = [](const std::pair<DS, RealRoot>& x, const std::pair<DS, RealRoot>& y) {
                return x.first < y.first || (x.first == y.first && x.second < y.second);
            };
            std::sort(a.begin(), a.end(), less);
            std::sort(c.begin(), c.end(), less);
            bool same = a.size() == c.size();
            for (size_t i = 0; same && i < a.size(); ++i) same = a[i].first == c[i].first && a[i].second == c[i].second;
            check(same, name + ": quarter turn changes the local maxima of u " + std::to_string(k.first) + " " + k.second.str());
        }
        // Mirror image: stored vertex i is the mirror of n - 1 - i.
        std::vector<prs::Point> mir;
        for (const auto& p : P.vertices()) mir.emplace_back(-p.x, p.y);
        const prs::SimplePolygon Pm(mir);
        const Result Bm = run(Pm, false, name + " mirrored", cde);
        for (const auto& [k, v] : A.best) {
            const auto it = Bm.best.find({n - 1 - k.first, k.second.mirrored()});
            check(it != Bm.best.end() && v.has_value() == it->second.has_value() && (!v || *v == *it->second),
                  name + ": mirror image changes the largest area of u " + std::to_string(k.first) + " " + k.second.str());
        }
        // B as a cross-check against b_reference.hpp.
        if (s == 0) {
            const Result Bp = run(P, false, name, b);
            const bref::Reference bre(P);
            for (int u = 0; u < n; ++u) {
                if (!P.is_reflex(u)) continue;
                std::map<int, std::optional<RealRoot>> bb;  // type -> best
                for (int pi = 0; pi < bref::NumPatterns; ++pi)
                    for (const auto& Z : bre.determining_sets(u, static_cast<bref::Pattern>(pi)))
                        for (const auto& m : bre.local_maxima(Z)) {
                            auto& x = bb[bref::type_of(Z.pattern)];
                            if (!x || m.area > *x) x = m.area;
                        }
                for (int ty = 1; ty <= 3; ++ty) {
                    const auto& mine = Bp.best_subtype.count({u, "B" + std::to_string(ty)})
                                           ? Bp.best_subtype.at({u, "B" + std::to_string(ty)})
                                           : std::optional<RealRoot>();
                    const auto& theirs = bb[ty];
                    check(mine.has_value() == theirs.has_value() && (!mine || *mine == *theirs),
                          name + ": B" + std::to_string(ty) + " of u " + std::to_string(u) + " differs from b_reference");
                }
            }
        }
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "determining sets " << ds << ", local maxima " << lm << ", " << secs << " s\n";
    std::cout << "placements per subtype (with u on top), feasible somewhere / total:";
    for (const auto& base : pref::canonical_subtypes())
        if (cde.count(base.subtype))
            std::cout << " " << base.subtype << " " << placements_found[base.subtype] << "/" << pref::placements(base).size() << ";";
    std::cout << "\n(u, placement) pairs with a feasible rectangle:";
    for (const auto& [k, v] : feasible) std::cout << " " << k << " " << v << ";";
    std::cout << "\ntest_pattern_reference: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
