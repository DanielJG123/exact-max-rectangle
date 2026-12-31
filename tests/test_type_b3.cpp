// Type B3 (Section 4.6), the paper's per-pair procedure (type_b3.hpp), against the
// brute-force reference (tests/b_reference.hpp).
//
// A B3 rectangle has two side contacts (on the sides at corner c) and a corner contact on
// edge e at the opposite corner: at the midpoint of pq or at an endpoint of e (spec/03 3.11).
// The reference lists it once per side contact on top, as c=TR or c=TL; the two are mirror
// images, and the mirror placement is found by the same procedure on the mirror image of P.
// Rectangles are compared over all top vertices together: the side contacts, e (midpoint)
// or the corner vertex, the orientation modulo a quarter turn and the exact area.
//
// The reference lists every local maximum of each shape on its feasible intervals. The
// paper's procedure reports the local maxima of Gamma_theta(Z) (the midpoint, clamped to e)
// and the ends of B3 intervals at the top-right corner (spec/03 3.19). So:
// - required: every interior reference maximum of the clamped function (the midpoint shape,
//   or an endpoint shape where the midpoint is off e beyond that endpoint);
// - not required, counted: interval ends (a breaking configuration, another type's or a
//   corner end), and interior maxima of an endpoint shape where the clamped function uses
//   another piece (the corner can slide along e and enlarge the rectangle);
// - everything reported must be in the reference, except corner ends, which are checked to
//   be feasible rectangles (by the solver's ray shots) with the reference's exact area;
// - every reference end and endpoint-shape maximum not reported is explained (issue #44):
//   reported by another production type (B1, B2, C, D, E), or shown by the pattern reference
//   not to be a local maximum over P's rectangles (rect_signature.hpp, explain_end).
#include "b_reference.hpp"
#include "choi/general_position.hpp"
#include "choi/largest.hpp"
#include "choi/mirror.hpp"
#include "choi/type_b.hpp"
#include "choi/type_b3.hpp"
#include "choi/type_cd.hpp"
#include "choi/type_f.hpp"
#include "rect_signature.hpp"
#include "polygons.hpp"
#include "notched_ring.hpp"

#include <array>
#include <chrono>
#include <iostream>
#include <map>
#include <optional>
#include <random>

using choi::Angle;
using choi::FieldValue;
using choi::Rational;
using choi::RealRoot;

static long failures = 0, checks = 0;
static bool check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 30) std::cerr << "FAILED: " << what << "\n";
    return ok;
}

// The portable notched square (tests/notched_ring.hpp): the same polygon on every platform
// (review 5; std::uniform_real_distribution and argument order are implementation-defined).
using choi_test::notched;

struct Rect {
    std::array<int, 2> sc;  // side contacts, sorted
    int edge, corner;       // corner vertex, -1 for the midpoint (then edge >= 0, else -1)
    RealRoot t, area;
    bool endpoint, required;
    std::string how;
    // Reference rectangles, in their pass's polygon (for explain_end): pass, chart, t, box, signature.
    int pass = 0, q = 0;
    RealRoot tn;
    std::array<FieldValue, 4> box{};
    choi_test::Sig sig;
};
static auto key(const Rect& x) { return std::tie(x.sc, x.edge, x.corner); }
static bool less_rect(const Rect& x, const Rect& y) {
    if (key(x) != key(y)) return key(x) < key(y);
    return x.t < y.t;
}
static bool same_rect(const Rect& x, const Rect& y) { return !less_rect(x, y) && !less_rect(y, x); }
static Rect make(std::array<int, 2> sc, int edge, int corner, const RealRoot& t, const RealRoot& area, bool endpoint,
                 bool required, std::string how) {
    std::sort(sc.begin(), sc.end());
    return {sc, edge, corner, t, area, endpoint, required, std::move(how), 0, 0, RealRoot(), {}, {}};
}
static std::string show(const Rect& x) {
    return "{sc " + std::to_string(x.sc[0]) + " " + std::to_string(x.sc[1]) + ", e " + std::to_string(x.edge) + ", corner " +
           std::to_string(x.corner) + ", t " + std::to_string(x.t.approx()) + ", area " + std::to_string(x.area.approx()) +
           (x.endpoint ? ", end" : "") + ", " + x.how + "}";
}

// The midpoint's parameter along Z.edge at th (0 and 1 at its endpoints): which piece of the
// clamped function is active there.
static int active_shape(const bref::Reference& R, const prs::SimplePolygon& P, bref::DS Z, const Angle& th) {
    Z.shape = bref::Shape::Mid;
    const auto r = R.rectangle(Z, th.quadrant());
    for (const auto* f : {&r.L, &r.B})
        if (choi::sign_at(f->D, th.t) == 0) return -1;
    const FieldValue cx = choi::value_at(r.L, th.t), cy = choi::value_at(r.B, th.t);
    if (Z.pattern == bref::Pattern::B3_TL) return -1;  // not used: the TL placement is taken on the mirror
    const auto a = choi::local_at(P.vertex(Z.edge), th), b = choi::local_at(P.vertex(P.next(Z.edge)), th);
    const FieldValue d1 = (cx - a.x) * (b.x - a.x) + (cy - a.y) * (b.y - a.y);
    const FieldValue d2 = (cx - b.x) * (a.x - b.x) + (cy - b.y) * (a.y - b.y);
    if (sgn(d1) < 0) return static_cast<int>(bref::Shape::EndA);
    if (sgn(d2) < 0) return static_cast<int>(bref::Shape::EndB);
    return static_cast<int>(bref::Shape::Mid);
}

// Randomized 9-vertex general-position integer lattice polygon with two axis-parallel flush
// walls meeting the top (y = B) and right (x = B) of the B3 box [10, B] x [10, B], plus a
// slope -1 bottom-left wall through (10, 10). Exercises TypeB3::end_of_I when
// corner_contained(v, 0) holds at an endpoint of I for all four top/right contacts (issue #83).
static std::pair<std::vector<prs::Point>, long long> random_double_flush(unsigned seed) {
    std::mt19937_64 g(seed);
    auto pick = [&](int lo, int hi) { return lo + static_cast<int>(g() % static_cast<unsigned long long>(hi - lo + 1)); };
    for (int attempt = 0; attempt < 128; ++attempt) {
        const int L = pick(8, 11);
        const int B = 10 * L + 10;
        const int ry1 = pick(28, 40);
        const int ry2 = pick(B - 40, B - 28);
        const int tx1 = pick(28, 40);
        const int tx2 = pick(B - 40, B - 28);
        std::vector<prs::Point> ring{
            {-10, 30},
            {30, -10},
            {B + pick(5, 9), -pick(3, 8)},
            {B, ry1},
            {B, ry2},
            {B + pick(5, 9), B + pick(5, 9)},
            {tx2, B},
            {tx1, B},
            {-pick(3, 8), B + pick(5, 9)},
        };
        try {
            const prs::SimplePolygon P(ring);
            if (!choi::collinear_triple(P).has_value()) {
                const long long box_area = static_cast<long long>(10 * L) * static_cast<long long>(10 * L);
                return {std::move(ring), box_area};
            }
        } catch (const std::exception&) {
        }
    }
    throw std::runtime_error("random_double_flush: failed to generate a general-position lattice polygon");
}

int main(int argc, char** argv) {
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 2;
    const auto t0 = std::chrono::steady_clock::now();
    long rotations = 0, matched = 0, ref_total = 0, ref_required = 0, required = 0, missed = 0, ends_not_found = 0, slid = 0,
         corner_ends = 0, ends_matched = 0, explained = 0;
    choi::TypeB3::Stats stats;
    // Every ball-walk decision on a vertex shot is checked against the exact walk (issue #160).
    choi::TypeB3::cross_check_arb().store(true);
    auto test_one = [&](const std::string& where, const prs::SimplePolygon& P0) {
        std::vector<Rect> ours, ref;
        // The original placement (c = TR) on P, and the mirror placement on the mirror image.
        const choi::Mirror Mi(P0);
        for (int pass = 0; pass < 2; ++pass) {
            const prs::SimplePolygon& P = pass == 0 ? P0 : Mi.polygon();
            auto o = [&](int w) { return pass == 0 || w < 0 ? w : Mi.vertex_to_original(w); };
            auto oe = [&](int e) { return pass == 0 || e < 0 ? e : Mi.edge_to_original(e); };
            auto ot = [&](const RealRoot& t) { return pass == 0 ? t : choi::Mirror::t_to_original(t); };
            const choi::EventMap M(P);
            const bref::Reference R(P);
            for (int u = 0; u < P.size(); ++u) {
                if (!P.is_reflex(u)) continue;
                for (const auto& Z : R.determining_sets(u, bref::Pattern::B3_TR))
                    for (const auto& m : R.local_maxima(Z)) {
                        const int corner = Z.shape == bref::Shape::Mid ? -1 : Z.shape == bref::Shape::EndA ? Z.edge : P.next(Z.edge);
                        // Required: an interior maximum of the clamped function.
                        const bool req = !m.endpoint && active_shape(R, P, Z, m.th) == static_cast<int>(Z.shape);
                        Rect x = make({o(Z.top), o(Z.right)}, corner >= 0 ? -1 : oe(Z.edge), o(corner), ot(m.th.t), m.area,
                                      m.endpoint, req, pass ? "mirror" : "original");
                        const int q = ((m.th.quadrant() % 4) + 4) % 4;
                        const auto rr = R.rectangle(Z, q);
                        bool defined = true;
                        for (const auto* f : {&rr.L, &rr.B, &rr.R, &rr.T}) defined = defined && choi::sign_at(f->D, m.th.t) != 0;
                        if (defined) {
                            x.pass = pass, x.q = q, x.tn = m.th.t;
                            x.box = {choi::value_at(rr.L, m.th.t), choi::value_at(rr.B, m.th.t), choi::value_at(rr.R, m.th.t),
                                     choi::value_at(rr.T, m.th.t)};
                            x.sig = choi_test::signature(P, q, m.th.t, x.box);
                        }
                        ref.push_back(std::move(x));
                    }
                if (!choi::DoubleStaircase::tangent_range(P, u)) continue;
                try {
                    const choi::TypeB3 B(M, u, false, nullptr, &stats);
                    ++rotations;
                    // The same maxima, in the same order, without the Mid-region skip (#150).
                    {
                        choi::TypeB3::mid_region_skip().store(false);
                        const choi::TypeB3 B0(M, u);
                        choi::TypeB3::mid_region_skip().store(true);
                        bool same = B0.maxima().size() == B.maxima().size();
                        for (size_t k = 0; same && k < B.maxima().size(); ++k) {
                            const auto &a = B.maxima()[k], &b = B0.maxima()[k];
                            same = a.th == b.th && a.area == b.area && a.right == b.right && a.edge == b.edge &&
                                   a.corner == b.corner && a.endpoint == b.endpoint;
                        }
                        check(same, where + " pass " + std::to_string(pass) + " u " + std::to_string(u) +
                                        ": maxima differ without the Mid-region skip");
                    }
                    for (const auto& m : B.maxima()) {
                        // The reported area is the reference's area function at that orientation.
                        const bref::DS Z{bref::Pattern::B3_TR, u, -1, -1, m.right, m.corner >= 0 ? m.corner : m.edge,
                                         m.corner >= 0 ? bref::Shape::EndA : bref::Shape::Mid};
                        check(choi::value_at(R.area(Z, m.th.quadrant()), m.th.t).to_root() == m.area,
                              where + ": reported area is not the rectangle's");
                        ours.push_back(make({o(m.u), o(m.right)}, oe(m.edge), o(m.corner), ot(m.th.t), m.area, m.endpoint, false,
                                            (pass ? "mirror top " : "top ") + std::to_string(o(m.u))));
                    }
                } catch (const std::exception& e) {
                    check(false, where + " pass " + std::to_string(pass) + " u " + std::to_string(u) + ": " + e.what());
                }
            }
        }
        // A rectangle listed under both edges of its corner vertex is one rectangle: merge,
        // keeping it required if either listing is.
        std::sort(ref.begin(), ref.end(), less_rect);
        std::vector<Rect> merged;
        for (const auto& r : ref) {
            if (!merged.empty() && same_rect(merged.back(), r)) {
                merged.back().required = merged.back().required || r.required;
                merged.back().endpoint = merged.back().endpoint && r.endpoint;
            } else {
                merged.push_back(r);
            }
        }
        ref = std::move(merged);
        // Lazily: the other production types' maxima (B1, B2, B3, C, D, E on P and on its mirror
        // image, F on P) as (signature, t) in P's numbering, and per pass the pattern reference.
        std::optional<choi_test::Reported> prod;
        std::array<std::optional<pref::Reference>, 2> pref_of;
        auto to_original = [&](choi_test::Sig sg, RealRoot t, int pass) {
            if (pass == 1) {
                for (int& v : sg)
                    v = v >= 2000 ? 2000 + Mi.edge_to_original(v - 2000) : v >= 1000 ? 1000 + Mi.vertex_to_original(v - 1000)
                                                                                    : Mi.vertex_to_original(v);
                std::sort(sg.begin(), sg.end());
                t = choi::Mirror::t_to_original(t);
            }
            return std::make_pair(sg, t);
        };
        auto explain = [&](const Rect& x) -> std::string {
            const prs::SimplePolygon& P = x.pass == 0 ? P0 : Mi.polygon();
            if (x.sig.empty()) return "";
            if (!prod) {
                prod.emplace();
                for (int pass = 0; pass < 2; ++pass) {
                    const prs::SimplePolygon& Pq = pass == 0 ? P0 : Mi.polygon();
                    auto add = [&](int q, const RealRoot& t, const std::array<FieldValue, 4>& box) {
                        prod->insert(to_original(choi_test::signature(Pq, q, t, box), t, pass));
                    };
                    const choi::EventMap M(Pq);
                    for (int u = 0; u < Pq.size(); ++u) {
                        if (!Pq.is_reflex(u) || !choi::DoubleStaircase::tangent_range(Pq, u)) continue;
                        auto take = [&](const auto& ms) {
                            for (const auto& m : ms) add(((m.th.quadrant() % 4) + 4) % 4, m.th.t, m.box);
                        };
                        take(choi::TypeB1(M, u).maxima());
                        take(choi::TypeB2(M, u).maxima());
                        take(choi::TypeB3(M, u).maxima());
                        take(choi::TypeC(M, u).maxima());
                        take(choi::TypeD(M, u).maxima());
                        take(choi::TypeE(M, u).maxima());
                    }
                    if (pass == 0) {
                        const prs::RayShooter shooter(Pq.vertices());
                        choi::TypeF F(shooter);
                        for (const auto& c : F.run()) {
                            const int q = ((c.th.quadrant() % 4) + 4) % 4;
                            const auto& r = F.rect(c.Z, q);
                            bool defined = true;
                            for (const auto* f : {&r.L, &r.B, &r.R, &r.T}) defined = defined && choi::sign_at(f->D, c.th.t) != 0;
                            if (defined)
                                add(q, c.th.t, {choi::value_at(r.L, c.th.t), choi::value_at(r.B, c.th.t), choi::value_at(r.R, c.th.t),
                                                choi::value_at(r.T, c.th.t)});
                        }
                    }
                }
            }
            if (prod->count(to_original(x.sig, x.tn, x.pass))) return "reported by production";
            if (!pref_of[x.pass]) pref_of[x.pass].emplace(P);
            return choi_test::explain_end(P, *pref_of[x.pass], {}, x.sig, x.q, x.tn, x.box, {});
        };
        std::sort(ours.begin(), ours.end(), less_rect);
        ours.erase(std::unique(ours.begin(), ours.end(), same_rect), ours.end());
        ref_total += static_cast<long>(ref.size());
        for (const auto& r : ref) ref_required += r.required;
        size_t i = 0, j = 0;
        while (i < ours.size() || j < ref.size()) {
            if (j == ref.size() || (i < ours.size() && less_rect(ours[i], ref[j]))) {
                // Reported but not a reference maximum: must be a corner end (theta_1, theta_2).
                const Rect& x = ours[i++];
                ++corner_ends;
                check(x.endpoint, where + ": an interior maximum not in the reference " + show(x));
            } else if (i == ours.size() || less_rect(ref[j], ours[i])) {
                const Rect& x = ref[j++];
                if (x.required) {
                    ++missed;
                    check(false, where + ": a required maximum not found " + show(x));
                } else {
                    ++(x.endpoint ? ends_not_found : slid);
                    const std::string why = explain(x);
                    const bool ok = !why.empty() && why.find("NOT") == std::string::npos;
                    explained += ok;
                    if (std::getenv("B3_LIST") || !ok) std::cout << where << ": not reported " << show(x) << ": " << (why.empty() ? "UNEXPLAINED" : why) << '\n';
                    check(ok, where + ": an unreported reference rectangle is not explained " + show(x));
                }
            } else {
                const Rect &a = ours[i++], &b = ref[j++];
                if (std::getenv("B3_LIST")) std::cout << "matched " << show(b) << (b.required ? " required" : "") << '\n';
                check(a.area == b.area, where + ": area differs " + show(a) + " vs " + show(b));
                required += b.required;
                ++matched;
                ends_matched += b.endpoint;
            }
        }
    };
    for (int s = 0; s < polygons; ++s) {
        const auto ring = s % 3 == 1 ? prs_test::star(12, 200 + s, 0.05) : notched(1 + (s / 3) % 2, 200 + s);
        test_one("polygon " + std::to_string(s), prs::SimplePolygon(ring));
    }
    // Issue #83: randomized axis-flush double-contact lattice polygons against B3 reference and
    // pruned largest_all (1 and 2 threads).
    for (unsigned seed : {900u, 901u, 902u}) {
        const auto [ring, min_area] = random_double_flush(seed);
        const std::string where = "double-flush lattice(" + std::to_string(seed) + ")";
        const prs::SimplePolygon P(ring);
        test_one(where, P);
        const auto full = choi::largest_rectangles(P);
        const auto fast1 = choi::largest_all(P, nullptr, 1);
        const auto fast2 = choi::largest_all(P, nullptr, 2);
        const RealRoot target(Rational(static_cast<long>(min_area)));
        check(!full.empty() && full.size() == fast1.size() && full.size() == fast2.size(),
              where + ": largest_rectangles and pruned largest_all disagree on optima count");
        if (!full.empty() && !fast1.empty() && !fast2.empty()) {
            check(!(full[0].area < target), where + ": unpruned optimum is below the B3 double-flush box area");
            check(fast1[0].area == full[0].area && fast1[0].type == full[0].type,
                  where + ": pruned 1-thread largest_all differs from largest_rectangles");
            check(fast2[0].area == full[0].area && fast2[0].type == full[0].type,
                  where + ": pruned 2-thread largest_all differs from largest_rectangles");
        }
    }
    check(stats.arb_disagreements == 0, "B3 ball-walk decisions all agree with the exact walk");
    check(stats.mid_skips > 0, "B3 skipped some Mid derivatives with no root where Mid is active");
    check(stats.arb_misses > 0 && stats.arb_reaches > 0, "B3 ball walk decided some vertex shots each way");
    std::cout << "vertex shots decided by the ball walk: short " << stats.arb_misses << ", reaching "
              << stats.arb_reaches << " (disagreements "
              << stats.arb_disagreements << ")\n";
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "rotations " << rotations << ", pairs " << stats.pairs << ", theta_Z " << stats.theta_z
              << ", derivatives with no root in I " << stats.root_skips << ", Mid derivatives with no root where Mid is active "
              << stats.mid_skips << ", corner searches "
              << stats.searches << ", containment checks " << stats.checks << ", shots " << stats.shots
              << " (most triangles in one " << stats.max_faces << ")\n"
              << "reference B3 local maxima " << ref_total << ": matched " << matched << " (required " << required
              << ", ends " << ends_matched << "), required not found " << missed << "; not required and not reported: ends "
              << ends_not_found << ", endpoint-shape maxima off the clamped function " << slid << " (" << explained
              << " of these explained)"
              << "; corner ends reported beyond the reference " << corner_ends << "; " << secs << " s\n";
    std::cout << "test_type_b3: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
