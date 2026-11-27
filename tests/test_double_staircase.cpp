// The double staircase (Section 4.3) against the definition.
//
// For every reflex vertex u with a nonempty interval I, the double staircase is run over
// I with the merged event queue of u. At rational orientations between events it checks:
// - S_theta(u) and S_{theta+pi/2}(u) against choi::staircase at theta and theta + pi/2;
// - f(t) (Section 4.4, by binary search on S_{theta+pi/2}(u)) for every tip t of
//   S_theta(u), against the step of the reference S_{theta+pi/2}(u) at t's height;
// - double staircase events: for every tip t of S_theta(u) and t' of S_{theta+pi/2}(u)
//   present at two consecutive orientations, the order of their heights changes exactly
//   when a double staircase event for (t, t') was reported in between.
// On 6 small polygons the orientations are one per interval of the brute-force
// catalogue of both staircases (so every change is seen), and every event angle must be a
// catalogue candidate; on 12 larger polygons they are one between every two consecutive
// events of the queue.
#include "choi/double_staircase.hpp"
#include "event_catalogue.hpp"
#include "polygons.hpp"

#include <chrono>
#include <iostream>
#include <map>

using choi::Angle;
using choi::Rational;
using choi::RealRoot;
using DS = choi::DoubleStaircase;

static long failures = 0, checks = 0;
static bool check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 20) std::cerr << "FAILED: " << what << "\n";
    return ok;
}

static catalogue::Signature sig(const std::vector<choi::Step>& steps) {
    catalogue::Signature s;
    for (const auto& st : steps) s.emplace_back(st.a, st.b, st.oblique);
    return s;
}

// Reflex extremal vertices of a reference staircase.
template <class FT>
static std::vector<int> tips(const prs::SimplePolygon& P, const choi::Staircase<FT>& S) {
    std::vector<int> out;
    for (const auto& st : S.steps)
        for (int w : {st.a, st.b})
            if (w >= 0 && P.is_reflex(w) && std::find(out.begin(), out.end(), w) == out.end()) out.push_back(w);
    return out;
}

struct Checker {
    const prs::SimplePolygon& P;
    int u;
    std::string where;
    std::map<std::pair<int, int>, int> prev_order;  // (tip of S_theta, tip of S_theta+pi/2) -> sign of y difference
    bool have_prev = false;
    size_t seen_pairs = 0;
    long samples = 0, f_checked = 0, flips = 0;

    bool at(const DS& ds, const Angle& th) {
        const Rational t = th.t.rational_value();
        const auto ref1 = choi::staircase(P, u, th.quadrant(), t);
        const auto ref2 = choi::staircase(P, u, (th.quadrant() + 1) % 4, t);
        ++samples;
        const std::string w = where + " at " + std::to_string(th.approx());
        if (!check(sig(ds.low().steps()) == catalogue::signature(ref1), w + ": S_theta(u) differs")) return false;
        if (!check(sig(ds.right().steps()) == catalogue::signature(ref2), w + ": S_theta+pi/2(u) differs")) return false;
        // f(t) by brute force: the step of ref2 with a'_x' <= t_y < b'_x'.
        std::vector<int> ext{0};
        for (size_t i = 1; i + 1 < ref2.nodes.size(); ++i)
            if (ref2.nodes[i].vertex >= 0) ext.push_back(static_cast<int>(i));
        ext.push_back(static_cast<int>(ref2.nodes.size()) - 1);
        const auto T1 = tips(P, ref1), T2 = tips(P, ref2);
        for (int tp : T1) {
            const Rational y = choi::local_coordinates(P.vertex(tp), th.quadrant(), t).y;
            std::optional<int> want;
            for (size_t k = 0; k + 1 < ext.size(); ++k)
                if (ref2.nodes[static_cast<size_t>(ext[k])].p.x <= y && y < ref2.nodes[static_cast<size_t>(ext[k + 1])].p.x)
                    want = ref2.steps[k].b;
            ++f_checked;
            if (!check(ds.f(tp, th) == want, w + ": f(" + std::to_string(tp) + ") differs")) return false;
        }
        // Order of heights of tip pairs, against the reported double staircase events.
        std::map<std::pair<int, int>, int> order;
        for (int a : T1)
            for (int b : T2)
                if (a != b)
                    order[{a, b}] = sgn(Rational(choi::local_coordinates(P.vertex(a), th.quadrant(), t).y -
                                                 choi::local_coordinates(P.vertex(b), th.quadrant(), t).y));
        const auto& found = ds.pair_events();
        std::map<std::pair<int, int>, int> reported;
        for (size_t i = seen_pairs; i < found.size(); ++i) reported[{found[i].low_tip, found[i].right_tip}]++;
        seen_pairs = found.size();
        if (have_prev) {
            for (const auto& [pr, sgnow] : order) {
                auto it = prev_order.find(pr);
                if (it == prev_order.end()) continue;
                const bool flipped = it->second != sgnow;
                flips += flipped;
                const bool rep = reported.count(pr) > 0;
                if (!check(flipped == rep, w + ": tips " + std::to_string(pr.first) + ", " + std::to_string(pr.second) +
                                               (flipped ? " swapped heights without a reported event"
                                                        : " kept their order but an event was reported")))
                    return false;
            }
        }
        prev_order = std::move(order);
        have_prev = true;
        return true;
    }
};

int main(int argc, char** argv) {
    const int small = argc > 1 ? std::atoi(argv[1]) : 6;
    const int large = argc > 2 ? std::atoi(argv[2]) : 12;
    const int only_polygon = argc > 3 ? std::atoi(argv[3]) : -1;
    long rotations = 0, samples = 0, f_checked = 0, flips = 0, empty_I = 0;
    DS::Stats total;
    const auto t0 = std::chrono::steady_clock::now();
    for (int s = 0; s < small + large; ++s) {
        const bool is_small = s < small;
        const int id = is_small ? s : 100 + (s - small);
        if (only_polygon >= 0 && id != only_polygon) continue;
        const int k = s - small;
        const auto ring = is_small ? (s % 3 == 0   ? prs_test::star(7 + s % 6, s, 0.05)
                                      : s % 3 == 1 ? prs_test::comb(1 + s % 2, s)
                                                   : prs_test::spiral(2 + s % 3, s))
                                   : (k % 6 == 4   ? prs_test::comb(3 + k % 2, 1000 + k)
                                      : k % 6 == 5 ? prs_test::spiral(5 + k % 2, 1000 + k)
                                                   : prs_test::star(14 + 2 * (k % 4), 1000 + k, 0.05));
        const prs::SimplePolygon P(ring);
        const int n = P.size();
        const choi::EventMap M(P);
        std::vector<std::vector<std::vector<RealRoot>>> cat;
        if (is_small)
            for (int q = 0; q < 4; ++q) cat.push_back(catalogue::candidates(P, q));
        for (int u = 0; u < n; ++u) {
            if (!P.is_reflex(u)) continue;
            if (!DS::tangent_range(P, u)) {
                ++empty_I;
                continue;
            }
            const std::string where = "polygon " + std::to_string(id) + " u " + std::to_string(u);
            try {
                DS ds(M, u);
                ++rotations;
                Checker C{P, u, where, {}, false, 0, 0, 0, 0};
                bool ok = true;
                if (is_small) {
                    // Catalogue of both staircases: S_theta+pi/2 at theta is quadrant q + 1.
                    std::vector<Angle> bounds{ds.start()};
                    for (int qq = ds.start().q; qq <= ds.end().q; ++qq)
                        for (int sh : {0, 1})
                            for (const auto& t : cat[(qq + sh) % 4][u]) {
                                const Angle a(qq, t);
                                if (a > ds.start() && a < ds.end()) bounds.push_back(a);
                            }
                    bounds.push_back(ds.end());
                    std::sort(bounds.begin(), bounds.end());
                    bounds.erase(std::unique(bounds.begin(), bounds.end()), bounds.end());
                    for (size_t i = 0; i + 1 < bounds.size() && ok; ++i) {
                        const Angle th = choi::angle_between(bounds[i], bounds[i + 1]);
                        ds.advance_to(th);
                        ok = C.at(ds, th);
                    }
                    if (ok) {
                        ds.advance_to(ds.end());
                        auto in_cat = [&](const Angle& a) { return std::binary_search(bounds.begin(), bounds.end(), a); };
                        for (const Angle& a : ds.low().events())
                            if (!check(in_cat(a), where + ": S_theta event not in the catalogue")) break;
                        for (const Angle& a : ds.right().events())
                            if (!check(in_cat(DS::to_low(a)), where + ": S_theta+pi/2 event not in the catalogue")) break;
                        for (const auto& e : ds.pair_events())
                            if (!check(in_cat(e.th), where + ": double staircase event not in the catalogue")) break;
                    }
                } else {
                    Angle prev = ds.start();
                    while (ok) {
                        const auto nxt = ds.peek();
                        const Angle until = nxt ? *nxt : ds.end();
                        if (prev < until) ok = C.at(ds, choi::angle_between(prev, until));
                        if (!nxt) break;
                        prev = until;
                        while (ds.peek() && *ds.peek() == until) ds.process_next();
                    }
                }
                samples += C.samples;
                f_checked += C.f_checked;
                flips += C.flips;
                total.low_events += ds.stats().low_events;
                total.right_events += ds.stats().right_events;
                total.pair_candidates += ds.stats().pair_candidates;
                total.pair_events += ds.stats().pair_events;
            } catch (const std::exception& e) {
                check(false, where + ": " + e.what());
            }
        }
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "double staircases " << rotations << " (empty I: " << empty_I << "), compared orientations " << samples
              << ", f(t) checked " << f_checked << ", " << secs << " s\n";
    std::cout << "queue: S_theta candidates " << total.low_events << ", S_theta+pi/2 candidates " << total.right_events
              << ", double staircase candidates " << total.pair_candidates << " (real " << total.pair_events
              << "), tip pairs swapping heights " << flips << "\n";
    std::cout << "test_double_staircase: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
