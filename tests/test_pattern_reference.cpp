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
#include "notched_ring.hpp"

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

// A polygon with a D2 rectangle (none occurs on the other test polygons): a trapezoid
// narrowing upward, with a notch pointing down from the top (reflex tip 7) and one pointing
// up from the bottom (reflex tip 2). The rectangle from tip 7 down to tip 2 has its top
// corners on the slanted walls (edges 4 and 9) and its bottom corners clear of them.
// Coordinates perturbed so that no three vertices are collinear.
static prs_test::Ring d2_polygon() {
    return {{-3.0, -2.0}, {-0.6, -2.1}, {0.1, -0.9}, {0.7, -1.95}, {3.1, -2.05},
            {1.6, 2.0},   {0.55, 2.1},  {-0.05, 1.3}, {-0.45, 1.95}, {-1.5, 2.05}};
}

// The portable notched square (tests/notched_ring.hpp): the same polygon on every platform
// (review 5; std::uniform_real_distribution and argument order are implementation-defined).
using choi_test::notched;

// r: ref.rectangle(Z, q), computed once per chart by the caller (the formula is shared; what
// is independent is the test of the contacts and of containment).
static bool independent(const pref::Reference& ref, const prs::RayShooter& shooter, const DS& Z, int q,
                        const Rational& t, const pref::Reference::Rect& r) {
    const prs::SimplePolygon& P = ref.polygon();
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

// Why the two tests disagree: the sides, each side's ray shot, the edges meeting the open
// box and whether the centre is inside (in local coordinates).
static void explain(const pref::Reference& ref, const prs::RayShooter& shooter, const DS& Z, int q, const Rational& t) {
    const prs::SimplePolygon& P = ref.polygon();
    const auto r = ref.rectangle(Z, q);
    std::optional<Rational> s[4];
    for (int j = 0; j < 4; ++j) s[j] = pref::eval(r.S[j], t);
    if (!s[0] || !s[1] || !s[2] || !s[3]) {
        std::cerr << "    a side is undefined\n";
        return;
    }
    const Rational &T = *s[pref::T], &R = *s[pref::R], &B = *s[pref::B], &L = *s[pref::L];
    std::cerr << "    sc";
    for (int k = 0; k < 4; ++k) std::cerr << " " << Z.sc[k];
    std::cerr << " cc";
    for (int k = 0; k < 4; ++k) std::cerr << " " << Z.cc[k];
    std::cerr << " shape " << Z.shape << "; L " << L.get_d() << " B " << B.get_d() << " R " << R.get_d() << " T " << T.get_d()
              << "\n";
    const prs::Point w[4] = {choi::world_of(L, B, q, t), choi::world_of(R, B, q, t), choi::world_of(R, T, q, t),
                             choi::world_of(L, T, q, t)};
    static const char* nm[4] = {"bottom", "right", "top", "left"};
    for (int i = 0; i < 4; ++i) {
        try {
            const prs::Hit h = shooter.shoot(w[i], prs::Point(w[(i + 1) % 4].x - w[i].x, w[(i + 1) % 4].y - w[i].y));
            std::cerr << "    " << nm[i] << " side: shot t " << h.t.get_d() << (h.kind == prs::Hit::Edge ? " edge " : " vertex ")
                      << h.index << "\n";
        } catch (const std::exception& e) {
            std::cerr << "    " << nm[i] << " side: " << e.what() << "\n";
        }
    }
    auto loc = [&](int v) { return choi::local_coordinates(P.vertex(v), q, t); };
    for (int side = 0; side < 4; ++side) {
        if (Z.sc[side] < 0) continue;
        const auto a = loc(Z.sc[side]);
        const bool horiz = side == pref::T || side == pref::B;
        std::cerr << "    sc residual " << Rational((horiz ? a.y : a.x) - *s[side]).get_str().substr(0, 60) << "\n";
        std::cerr << "    sc " << Z.sc[side] << " on side " << side << ": on its line " << ((horiz ? a.y : a.x) == *s[side])
                  << ", strictly inside " << (horiz ? (L < a.x && a.x < R) : (B < a.y && a.y < T)) << " (" << a.x.get_d() << ", "
                  << a.y.get_d() << ")\n";
    }
    for (int c = 0; c < 4; ++c) {
        if (Z.cc[c] < 0) continue;
        const auto [vs, hs] = pref::corner_sides(c);
        const Rational cx = *s[vs], cy = *s[hs];
        const auto a = loc(Z.cc[c]), b = loc(P.next(Z.cc[c]));
        std::cerr << "    cc corner " << c << " on edge " << Z.cc[c] << ": on its line "
                  << ((b.x - a.x) * (cy - a.y) - (b.y - a.y) * (cx - a.x) == 0) << ", within "
                  << ((cx - a.x) * (b.x - a.x) + (cy - a.y) * (b.y - a.y) >= 0 && (cx - b.x) * (a.x - b.x) + (cy - b.y) * (a.y - b.y) >= 0)
                  << "\n";
    }
    for (int i = 0; i < 4; ++i) {
        try {
            std::cerr << "    " << nm[i] << " side segment_inside " << shooter.segment_inside(w[i], w[(i + 1) % 4]) << "\n";
        } catch (const std::exception& e) {
            std::cerr << "    " << nm[i] << " side segment_inside threw " << e.what() << "\n";
        }
    }
    std::vector<choi::LocalPoint<Rational>> W;
    for (int i = 0; i < P.size(); ++i) W.push_back(choi::local_coordinates(P.vertex(i), q, t));
    std::cerr << "    edges meeting the open box:";
    for (int i = 0; i < P.size(); ++i)
        if (pref::Reference::segment_meets_open_box(W[i], W[P.next(i)], L, B, R, T)) std::cerr << " " << i;
    std::cerr << "; box_in_polygon " << ref.box_in_polygon(L, B, R, T, q, t) << "\n";
}

// The k-th sample orientation, k^2 / 9 + 1 / 997. canonicalize(): gmpxx does not reduce a
// quotient built from two integers, and GMP's comparisons need canonical operands. Without it,
// for k a multiple of 3 the exact "vertex on its side" checks of independent() failed
// (polygon 0, u 2, E2, t = 35901/8973 = 3989/997; see the regression in main).
static Rational sample_t(int k) {
    Rational t = Rational(k * k, 9) + Rational(1, 997);
    t.canonicalize();
    return t;
}

// notched(1, 500) as MinGW-w64 GCC generates it, written out exactly (hex floats). The
// regression below names its vertices, and the generator is not portable: its
// std::uniform_real_distribution is implementation-defined (libc++ on macOS differs), and the
// order of the two draws in one emplace_back call is unspecified (GCC on Linux and on Windows
// differ). So other platforms generate a different polygon from the same seed.
static prs_test::Ring e2_regression_ring() {
    return {{-0x1.0637c6e817fd3p+0, -0x1.079a86a683be3p+0}, {-0x1.f67a1c6d4ceb2p-2, -0x1.fc7dd9ce5d0d7p-1},
            {-0x1.447d1f1e3fbb8p-6, -0x1.a28481a53689p-1},  {0x1.fcc2cd1bdc2c3p-2, -0x1.fb25dd3b56355p-1},
            {0x1.054f22a134698p+0, -0x1.01c3d82fd9c01p+0},  {0x1.025cf882a01f4p+0, -0x1.f8d5fae189cc8p-2},
            {0x1.9407201d9e5fcp-1, -0x1.2f8f44f04c57ep-6},  {0x1.00f9e9d29c1a9p+0, 0x1.fe2f778842ee2p-2},
            {0x1.fbb329854dbb1p-1, 0x1.f46082743616fp-1},   {0x1.f86e236125597p-2, 0x1.014ac075bbd8dp+0},
            {-0x1.02cc6b9bb5a39p-6, 0x1.b7c90f495cafap-1},  {-0x1.f9adb2791dd14p-2, 0x1.fbab23b9be96cp-1},
            {-0x1.0005ef1dd8b1p+0, 0x1.01855f30c1238p+0},   {-0x1.00c7a6a3a0d03p+0, 0x1.facebe53a1363p-2},
            {-0x1.2de8faf3ea979p-1, -0x1.1944ea137455p-8},  {-0x1.fd79eb9ea21f4p-1, -0x1.fab064b19f5cep-2}};
}

// The E2 disagreement of polygon 0 (notched(1, 500)), u 2, at q 1, t = 3989/997: the
// rectangle is in P with all four contacts, and both tests must say so, with t built
// canonical or not (the latter canonicalized as sample_t does).
static void regression_e2(const prs::SimplePolygon& P) {
    for (int k = 0; k < 16; ++k) {  // every sample orientation is canonical
        const Rational t = sample_t(k);
        Rational c = t;
        c.canonicalize();
        check(t.get_num() == c.get_num() && t.get_den() == c.get_den(), "sample " + std::to_string(k) + " is not canonical");
    }
    const pref::Reference ref(P);
    const prs::RayShooter shooter(P.vertices());
    const Pattern* e2 = nullptr;
    const auto subtypes = pref::canonical_subtypes();
    for (const auto& b : subtypes)
        if (b.subtype == "E2") e2 = &b;
    for (const Pattern& pl : pref::placements(*e2)) {
        DS Z;
        Z.pattern = pl;
        if (pl.sc[pref::T] && pl.sc[pref::L] && pl.cc[pref::BR] && pl.cc[pref::BL]) {
            Z.sc = {2, -1, -1, 6};
            Z.cc = {-1, -1, 9, 7};
        } else if (pl.sc[pref::T] && pl.sc[pref::R] && pl.cc[pref::TL] && pl.cc[pref::BL]) {
            Z.sc = {2, 14, -1, -1};
            Z.cc = {3, -1, -1, 5};
        } else {
            continue;
        }
        Rational raw(35901, 8973);  // not canonical
        Rational t = raw;
        t.canonicalize();
        const auto r = ref.rectangle(Z, 1);
        const std::string where = "regression E2 " + pl.str();
        check(t == Rational(3989, 997), where + ": canonical sample");
        check(ref.feasible_at(Z, r, 1, t), where + ": reference rejects the rectangle");
        check(independent(ref, shooter, Z, 1, t, r), where + ": independent test rejects the rectangle");
    }
}

struct Result {
    std::map<std::pair<int, Pattern>, std::vector<std::pair<DS, RealRoot>>> maxima;  // (u, placement)
    std::map<std::pair<int, Pattern>, std::optional<RealRoot>> best;
    std::map<std::pair<int, std::string>, std::optional<RealRoot>> best_subtype;  // (u, subtype)
    long ds = 0, lm = 0, sampled_ds = 0;
    pref::Stats stats;
    double check_s = 0, total_s = 0;  // the test's own sampling checks; the whole pass
};

static void print_stats(const std::string& what, const Result& r) {
    const pref::Stats& s = r.stats;
    std::cout << what << ": " << r.total_s << " s; DSs " << s.ds << " (enumerate " << s.enumerate_s << " s), charts " << s.charts
              << ", ruled out by pairs " << s.pair_rejected << " (" << s.pair_isolated << " pair polynomials, " << s.pairs_s
              << " s), rejected by one contact condition " << s.part_rejected << ", past the contact stage " << s.contact_charts << "; polynomials contact " << s.contact_polys << " ("
              << s.contact_isolated << " isolated, " << s.contact_s << " s), full " << s.full_polys << " (" << s.full_isolated
              << " isolated, " << s.roots_s << " s); samples " << s.samples << " (" << s.sample_s << " s), runs " << s.runs
              << "; rectangle " << s.rectangle_s << " s, local_maxima " << s.maxima_s << " s; test checks " << r.check_s << " s\n";
}

static int only_u() {
    const char* v = std::getenv("CHOI_PREF_U");
    return v ? std::atoi(v) : -1;
}
static std::set<std::string> subtypes_from_env(const std::set<std::string>& all) {
    const char* v = std::getenv("CHOI_PREF_SUBTYPES");  // e.g. "E2,C1"
    if (!v) return all;
    std::set<std::string> out;
    std::string cur;
    for (const char* c = v;; ++c) {
        if (*c == ',' || *c == 0) {
            if (all.count(cur)) out.insert(cur);
            cur.clear();
            if (*c == 0) break;
        } else {
            cur += *c;
        }
    }
    return out;
}

static Result run(const prs::SimplePolygon& P, bool sample, const std::string& name, const std::set<std::string>& only,
                  bool prune = true) {
    const auto t_pass = std::chrono::steady_clock::now();
    const pref::Reference ref(P, prune);
    const prs::RayShooter shooter(P.vertices());
    Result res;
    for (int u = 0; u < P.size(); ++u) {
        if (!P.is_reflex(u) || (only_u() >= 0 && u != only_u())) continue;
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
                    const auto t_check = std::chrono::steady_clock::now();
                    struct Done {
                        const std::chrono::steady_clock::time_point& t0;
                        double& acc;
                        ~Done() { acc += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }
                    } done{t_check, res.check_s};
                    const std::string where = name + " u " + std::to_string(u) + " " + pl.str();
                    ++res.sampled_ds;
                    for (int q = 0; q < 4; ++q) {
                        // Charts ruled out by the pair conditions are audited at every eighth DS:
                        // no sample there may be feasible by the independent test.
                        if (!ref.pairs_possible(Z, q) && res.sampled_ds % 8 != 0) continue;
                        const auto r = ref.rectangle(Z, q);
                        for (int k = 0; k < 16; ++k) {
                            const Rational t = sample_t(k);
                            const bool f = ref.feasible_at(Z, r, q, t), g = independent(ref, shooter, Z, q, t, r);
                            if (!check(f == g, where + ": feasibility differs at q " + std::to_string(q) + " t " + t.get_str() +
                                                   " (reference " + std::to_string(f) + ", independent " + std::to_string(g) + ")")) {
                                explain(ref, shooter, Z, q, t);
                                continue;
                            }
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
                            if (!check(zbest && !(RealRoot(a) > *zbest), where + ": a feasible sample beats every maximum")) {
                                std::cerr << "    sc";
                                for (int x : Z.sc) std::cerr << " " << x;
                                std::cerr << " cc";
                                for (int x : Z.cc) std::cerr << " " << x;
                                std::cerr << " shape " << Z.shape << "; sample q " << q << " t " << t.get_d() << " area " << a.get_d()
                                          << "; maxima:";
                                for (const auto& m : L)
                                    std::cerr << " (q " << m.th.quadrant() << " t " << m.th.t.approx() << " area " << m.area.approx()
                                              << (m.endpoint ? " end" : "") << ")";
                                std::cerr << "\n";
                                ref.set_debug(true);
                                ref.local_maxima(Z);
                                ref.set_debug(false);
                                std::cerr << "    feasible samples of this DS (q, t, area):";
                                for (int q2 = 0; q2 < 4; ++q2) {
                                    const auto r2 = ref.rectangle(Z, q2);
                                    for (int k2 = 0; k2 < 16; ++k2) {
                                        const Rational t2 = sample_t(k2);
                                        if (ref.feasible_at(Z, r2, q2, t2))
                                            std::cerr << " (" << q2 << ", " << t2.get_d() << ", " << pref::eval(ref.area(r2), t2)->get_d() << ")";
                                    }
                                }
                                std::cerr << "\n";
                            }
                        }
                    }
                    for (const auto& m : L) {
                        const int q = m.th.quadrant();
                        const RealRoot& ts = m.th.t;
                        const auto rq = ref.rectangle(Z, q), rp = ref.rectangle(Z, (q + 3) % 4);
                        const double d = ts.approx();
                        int sides = independent(ref, shooter, Z, q, choi::rational_between(ts, RealRoot(Rational(d + 1e-9))), rq) ? 1 : 0;
                        if (ts == RealRoot(Rational(0))) {
                            sides += independent(ref, shooter, Z, (q + 3) % 4, Rational(1000000000), rp) ? 1 : 0;
                        } else {
                            Rational lb(std::max(0.0, d - 1e-9));
                            if (!(RealRoot(lb) < ts)) lb = 0;
                            sides += independent(ref, shooter, Z, q, choi::rational_between(RealRoot(lb), ts), rq) ? 1 : 0;
                        }
                        // A singleton (issue #44) has no feasible orientation next to it.
                        check(sides >= (m.singleton ? 0 : m.endpoint ? 1 : 2), where + ": a local maximum is not next to feasible orientations");
                    }
                }
            }
        }
    }
    res.stats = ref.stats();
    res.total_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_pass).count();
    return res;
}

int main(int argc, char** argv) {
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 3;
    const int only_polygon = argc > 2 ? std::atoi(argv[2]) : -1;
    const std::set<std::string> cde = subtypes_from_env({"C1", "C2", "C3", "D1", "D2", "E1", "E2", "E3"}), b{"B1", "B2", "B3"};
    const auto t0 = std::chrono::steady_clock::now();
    {
#if defined(__GLIBCXX__) && defined(__MINGW32__)
        check(notched(1, 500) == e2_regression_ring(), "the written-out regression polygon is notched(1, 500)");
#endif
        const prs::SimplePolygon P0(e2_regression_ring());
        if (only_polygon <= 0) regression_e2(P0);  // once, with polygon 0 when the suite splits
    }
    // Without visibility pruning (issue #44), on a comb (its teeth hide each other, so pruning
    // removes sets): the same maxima, so pruning by production visibility hides nothing.
    if (only_polygon <= 0 && only_u() < 0) {
        const prs::SimplePolygon C(prs_test::comb(3, 600));
        // C, D and E (B's sets are compared the same way on the B reference, test_b_reference).
        const Result Ap = run(C, false, "comb pruned", cde), U = run(C, false, "comb unpruned", cde, false);
        long extra = 0, lost = 0;
        for (const auto& [k, v] : U.maxima) {
            std::set<std::pair<DS, RealRoot>> pr, up(v.begin(), v.end());
            if (const auto it = Ap.maxima.find(k); it != Ap.maxima.end()) pr.insert(it->second.begin(), it->second.end());
            for (const auto& x : up) extra += !pr.count(x);
            for (const auto& x : pr) lost += !up.count(x);
        }
        std::cout << "comb(3, 600), n " << C.size() << ": unpruned " << U.ds << " DSs, pruned " << Ap.ds << "; maxima only unpruned "
                  << extra << ", only pruned " << lost << " (of " << U.lm << ")\n";
        check(U.ds > Ap.ds, "comb: visibility pruning removes no set (the comparison is vacuous)");
        check(extra == 0 && lost == 0, "comb: the unpruned reference finds different maxima");
    }
    long ds = 0, lm = 0;
    std::map<std::string, long> feasible;  // subtype -> (u, placement) with a feasible rectangle
    std::map<std::string, long> placements_found;
    std::set<Pattern> seen;  // placements with a feasible rectangle in some polygon
    for (int s = 0; s < polygons; ++s) {
        if (only_polygon >= 0 && s != only_polygon) continue;
        const auto ring = s == 2 ? d2_polygon() : s % 2 == 0 ? notched(1, 500 + s) : prs_test::star(10, 500 + s, 0.4);
        const std::string name = "polygon " + std::to_string(s);
        const prs::SimplePolygon P(ring);
        const int n = P.size();
        const Result A = run(P, true, name, cde);
        print_stats(name + " main pass", A);
        ds += A.ds;
        lm += A.lm;
        for (const auto& [k, v] : A.best)
            if (v) {
                ++feasible[k.second.subtype];
                seen.insert(k.second);
            }
        if (only_u() >= 0) continue;  // debugging one top vertex: no invariance passes
        // Quarter turn.
        std::vector<prs::Point> rot;
        for (const auto& p : P.vertices()) rot.emplace_back(-p.y, p.x);
        const prs::SimplePolygon Pr(rot);
        const Result Br = run(Pr, false, name + " turned", cde);
        print_stats(name + " quarter turn", Br);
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
        print_stats(name + " mirror", Bm);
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
    for (const auto& p : seen) ++placements_found[p.subtype];
    std::cout << "placements per subtype (with u on top), feasible somewhere / total:";
    for (const auto& base : pref::canonical_subtypes())
        if (cde.count(base.subtype))
            std::cout << " " << base.subtype << " " << placements_found[base.subtype] << "/" << pref::placements(base).size() << ";";
    std::cout << "\n(u, placement) pairs with a feasible rectangle:";
    for (const auto& [k, v] : feasible) std::cout << " " << k << " " << v << ";";
    std::cout << "\ntest_pattern_reference: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
