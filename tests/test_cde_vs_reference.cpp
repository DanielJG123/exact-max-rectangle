// Production types C, D and E (type_cd.hpp) against the pattern reference
// (pattern_reference.hpp), on the reference test's polygons.
//
// Rectangles are compared geometrically. The key of a rectangle is its contact signature,
// computed exactly at its orientation in Q(t*) from its sides: every vertex strictly
// inside a side, every corner at a vertex, and every edge holding a corner in its relative
// interior. With it go t (the orientation modulo a quarter turn) and the exact area. This
// is independent of how either side labels the contacts, of which contact is on top, and
// of the mirror pass's numbering.
// - Production: for every reflex u with a nonempty interval I, every local maximum of
//   TypeC, TypeD and TypeE, and of TypeC on the mirror image of P.
// - Reference: every local maximum of every C, D and E determining set, every reflex top u.
// Checks:
// - every production maximum, interval ends included, is a reference maximum with the same
//   key and exact area;
// - every reference maximum is found, or is an interval end whose rectangle has contacts
//   beyond its own determining set's (a hand-over: it belongs to another type there; listed
//   with the extra contacts). Anything else is a real miss.
//
//   test_cde_vs_reference [polygons, default 3] [only polygon, -1 for all] [type_cd]
// With "type_cd", the polygons are test_type_cd's (spiky stars and notched polygons).
#include "choi/mirror.hpp"
#include "choi/type_b.hpp"
#include "choi/type_b3.hpp"
#include "choi/type_cd.hpp"
#include "choi/type_f.hpp"
#include "pattern_reference.hpp"
#include "rect_signature.hpp"
#include "polygons.hpp"
#include "notched_ring.hpp"

#include <algorithm>
#include <chrono>
#include <iostream>
#include <map>
#include <random>

using choi::FieldValue;
using choi::Rational;
using choi::RealRoot;

static long failures = 0, checks = 0;
static bool check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 30) std::cerr << "FAILED: " << what << "\n";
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

// Signature items: vertex w strictly inside a side -> w; a corner at vertex w -> 1000 + w;
// a corner in the relative interior of edge e -> 2000 + e.
using choi_test::Sig;
using choi_test::own_of;
using choi_test::show_sig;
using choi_test::signature;

struct Rect {
    Sig sig, own;  // own: the determining set's contacts (reference only)
    RealRoot t, area;
    bool endpoint;
    std::string how;
    int q = 0;                         // chart (reference only)
    std::array<FieldValue, 4> box{};   // left, bottom, right, top (reference only)
};

static bool key_less(const Rect& a, const Rect& b) {
    if (a.sig != b.sig) return a.sig < b.sig;
    return a.t < b.t;
}
static bool same_key(const Rect& a, const Rect& b) { return !key_less(a, b) && !key_less(b, a); }
static std::string show(const Rect& r) {
    return "{" + r.how + "; contacts " + show_sig(r.sig) + "; t " + std::to_string(r.t.approx()) + ", area " +
           std::to_string(r.area.approx()) + (r.endpoint ? ", end" : "") + "}";
}
static std::string type_of_id(int id0) {
    switch (id0) {
        case 31: return "C1";
        case 32: return "C2";
        case 33: return "C3";
        case 41: return "D1";
        case 42: return "D2";
        case 51: return "E1";
        case 52: return "E2";
        case 53: return "E3";
        default: return "id" + std::to_string(id0);
    }
}

int main(int argc, char** argv) {
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 3;
    const int only_polygon = argc > 2 ? std::atoi(argv[2]) : -1;
    const bool type_cd_polygons = argc > 3 && std::string(argv[3]) == "type_cd";
    const std::set<std::string> cde{"C1", "C2", "C3", "D1", "D2", "E1", "E2", "E3"};
    const auto t0 = std::chrono::steady_clock::now();
    long matched = 0, prod_ends_only = 0, handovers = 0, verified = 0, misses = 0, ref_total = 0, prod_total = 0;
    std::map<std::string, long> matched_by;  // "production type / reference subtype"
    for (int s = 0; s < polygons; ++s) {
        if (only_polygon >= 0 && s != only_polygon) continue;
        // Polygons 0 to 2 (the default): notched, star, the D2 polygon. Beyond them (wider
        // validation, issue #4): comb, spiral, a spiky star and a mild star, in turn.
        std::string family;
        prs_test::Ring ring;
        if (type_cd_polygons) {  // as in test_type_cd.cpp
            ring = s % 3 == 1 ? prs_test::star(12, 200 + s, 0.05) : notched(1 + (s / 3) % 2, 200 + s);
            family = s % 3 == 1 ? "star(12, 0.05)" : "notched(" + std::to_string(1 + (s / 3) % 2) + ")";
        } else if (s < 3) {
            ring = s == 2 ? d2_polygon() : s % 2 == 0 ? notched(1, 500 + s) : prs_test::star(10, 500 + s, 0.4);
            family = s == 2 ? "d2" : s % 2 == 0 ? "notched(1)" : "star(10, 0.4)";
        } else {
            switch ((s - 3) % 4) {
                case 0: ring = prs_test::comb(2, 500 + s), family = "comb(2)"; break;
                case 1: ring = prs_test::spiral(2, 500 + s), family = "spiral(2)"; break;
                case 2: ring = prs_test::star(12, 500 + s, 0.05), family = "star(12, 0.05)"; break;
                default: ring = prs_test::star(10, 500 + s, 0.4), family = "star(10, 0.4)"; break;
            }
        }
        const std::string name = "polygon " + std::to_string(s) + " (" + family + ", n " + std::to_string(ring.size()) + ")";
        const prs::SimplePolygon P(ring);
        // Reference.
        const pref::Reference ref(P);
        std::vector<Rect> R;
        std::set<int> ref_tops_without_range;
        for (int u = 0; u < P.size(); ++u) {
            if (!P.is_reflex(u)) continue;
            const bool has_range = choi::DoubleStaircase::tangent_range(P, u).has_value();
            for (const pref::Pattern& base : pref::canonical_subtypes()) {
                if (!cde.count(base.subtype)) continue;
                for (const pref::Pattern& pl : pref::placements(base))
                    for (const pref::DS& Z : ref.determining_sets(u, pl))
                        for (const auto& m : ref.local_maxima(Z)) {
                            const int q = m.th.quadrant();
                            const auto rc = ref.rectangle(Z, q);
                            const std::array<FieldValue, 4> box{choi::value_at(rc.S[pref::L], m.th.t), choi::value_at(rc.S[pref::B], m.th.t),
                                                                choi::value_at(rc.S[pref::R], m.th.t), choi::value_at(rc.S[pref::T], m.th.t)};
                            Rect r{signature(P, q, m.th.t, box), own_of(P, Z), m.th.t, m.area, m.endpoint,
                                   pl.str() + " top " + std::to_string(u), q, box};
                            if (!has_range) ref_tops_without_range.insert(u);
                            R.push_back(std::move(r));
                        }
            }
        }
        // Production.
        std::vector<Rect> Q;
        auto collect = [&](const prs::SimplePolygon& Pq, const choi::Mirror* Mi, bool c_only) {
            const choi::EventMap M(Pq);
            for (int u = 0; u < Pq.size(); ++u) {
                if (!Pq.is_reflex(u) || !choi::DoubleStaircase::tangent_range(Pq, u)) continue;
                auto take = [&](const std::vector<choi::LocalMaxF>& ms, const char* what) {
                    for (const auto& m : ms) {
                        const int q = ((m.th.quadrant() % 4) + 4) % 4;
                        Sig sg = signature(Pq, q, m.th.t, m.box);
                        RealRoot t = m.th.t;
                        if (Mi) {
                            for (int& x : sg)
                                x = x >= 2000 ? 2000 + Mi->edge_to_original(x - 2000)
                                    : x >= 1000 ? 1000 + Mi->vertex_to_original(x - 1000)
                                                : Mi->vertex_to_original(x);
                            std::sort(sg.begin(), sg.end());
                            t = choi::Mirror::t_to_original(t);
                        }
                        std::string id;
                        for (size_t k = 1; k < m.id.size(); ++k) id += " " + std::to_string(m.id[k]);
                        Q.push_back({sg, {}, t, m.area, m.endpoint,
                                     std::string(Mi ? "mirror " : "") + what + " " + type_of_id(m.id[0]) + " (id" + id + ") top " +
                                         std::to_string(Mi ? Mi->vertex_to_original(u) : u)});
                    }
                };
                try {
                    take(choi::TypeC(M, u).maxima(), "C");
                    if (c_only) continue;
                    take(choi::TypeD(M, u).maxima(), "D");
                    take(choi::TypeE(M, u).maxima(), "E");
                } catch (const std::exception& e) {
                    check(false, name + " u " + std::to_string(u) + ": " + e.what());
                }
            }
        };
        collect(P, nullptr, false);
        const choi::Mirror Mi(P);
        collect(Mi.polygon(), &Mi, true);
        // Production B1, B2, B3 (on P and on its mirror image) and F, for the hand-over checks
        // (issue #44), as (signature, t) in P's numbering.
        choi_test::Reported QB;
        for (int pass = 0; pass < 2; ++pass) {
            const prs::SimplePolygon& Pq = pass == 0 ? P : Mi.polygon();
            const choi::Mirror* Mp = pass == 0 ? nullptr : &Mi;
            auto add = [&](int q, const RealRoot& t0, const std::array<FieldValue, 4>& box) {
                Sig sg = signature(Pq, q, t0, box);
                RealRoot t = t0;
                if (Mp) {
                    for (int& x : sg)
                        x = x >= 2000 ? 2000 + Mp->edge_to_original(x - 2000)
                            : x >= 1000 ? 1000 + Mp->vertex_to_original(x - 1000)
                                        : Mp->vertex_to_original(x);
                    std::sort(sg.begin(), sg.end());
                    t = choi::Mirror::t_to_original(t);
                }
                QB.insert({sg, t});
            };
            const choi::EventMap M(Pq);
            for (int u = 0; u < Pq.size(); ++u) {
                if (!Pq.is_reflex(u) || !choi::DoubleStaircase::tangent_range(Pq, u)) continue;
                auto take = [&](const auto& ms) {
                    for (const auto& m : ms) add(((m.th.quadrant() % 4) + 4) % 4, m.th.t, m.box);
                };
                try {
                    take(choi::TypeB1(M, u).maxima());
                    take(choi::TypeB2(M, u).maxima());
                    take(choi::TypeB3(M, u).maxima());
                } catch (const std::exception& e) {
                    check(false, name + " u " + std::to_string(u) + " (B): " + e.what());
                }
            }
            if (pass == 0) {
                const prs::RayShooter shooter(P.vertices());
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
        // A hand-over is checked (issue #44): another production type reports the rectangle,
        // or a determining set (any reference subtype) holding it is feasible next to it with
        // the area growing away from it, so it is not a local maximum over P's rectangles.
        auto explain = [&](const Rect& x) { return choi_test::explain_end(P, ref, QB, x.sig, x.q, x.t, x.box, cde); };
        // Compare.
        auto dedup = [](std::vector<Rect>& v) {
            std::stable_sort(v.begin(), v.end(), key_less);
            std::vector<Rect> out;
            for (auto& r : v) {
                if (!out.empty() && same_key(out.back(), r)) {
                    check(out.back().area == r.area, "same rectangle, different areas: " + show(out.back()) + " vs " + show(r));
                    out.back().endpoint = out.back().endpoint && r.endpoint;  // an interior maximum under some DS
                    if (out.back().how.find(r.how) == std::string::npos && out.back().how.size() < 400) out.back().how += " | " + r.how;
                    continue;
                }
                out.push_back(std::move(r));
            }
            v = std::move(out);
        };
        dedup(R);
        dedup(Q);
        ref_total += static_cast<long>(R.size());
        prod_total += static_cast<long>(Q.size());
        for (int u : ref_tops_without_range) std::cout << name << ": reference maxima with top u " << u << ", which has an empty interval I\n";
        size_t i = 0, j = 0;
        while (i < Q.size() || j < R.size()) {
            if (j == R.size() || (i < Q.size() && key_less(Q[i], R[j]))) {
                // Every production maximum, interval ends included, must be a reference maximum.
                const Rect& x = Q[i++];
                if (x.endpoint) ++prod_ends_only;
                check(false, name + ": production " + (x.endpoint ? "interval end" : "maximum") + " not in the reference " + show(x));
            } else if (i == Q.size() || key_less(R[j], Q[i])) {
                const Rect& x = R[j++];
                Sig extra;
                std::set_difference(x.sig.begin(), x.sig.end(), x.own.begin(), x.own.end(), std::back_inserter(extra));
                if (x.endpoint && !extra.empty()) {
                    ++handovers;
                    const std::string why = explain(x);
                    const bool ok = !why.empty() && why.find("NOT") == std::string::npos;
                    verified += ok;
                    std::cout << name << ": hand-over " << show(x) << ", extra contacts " << show_sig(extra) << ": "
                              << (why.empty() ? "UNEXPLAINED" : why) << "\n";
                    check(ok, name + ": hand-over not verified " + show(x));
                } else {
                    ++misses;
                    check(false, name + ": reference maximum not found " + show(x) + (extra.empty() ? "" : ", extra contacts " + show_sig(extra)));
                }
            } else {
                check(Q[i].area == R[j].area, name + ": area differs " + show(Q[i]) + " vs " + show(R[j]));
                ++matched;
                ++matched_by[Q[i].how.substr(0, Q[i].how.find(" (")) .substr(0, 12)];
                ++i, ++j;
            }
        }
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "reference maxima " << ref_total << ", production maxima " << prod_total << " (distinct rectangles): matched " << matched
              << ", reference hand-over ends " << handovers << " (" << verified << " verified)"
              << ", production ends not in the reference " << prod_ends_only
              << ", real misses " << misses << "; " << secs << " s\n";
    std::cout << "matched by production family:";
    for (const auto& [k, v] : matched_by) std::cout << " " << k << " " << v << ";";
    std::cout << "\ntest_cde_vs_reference: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
