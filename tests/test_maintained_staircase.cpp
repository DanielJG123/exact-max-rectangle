// The maintained staircase (Section 4.2, Lemmas 9-12) against the definition.
//
// For every reflex vertex u, the rotation is replayed from start to end with the event
// map and the event queue. The reference is the brute-force event catalogue
// (event_catalogue.hpp), whose candidates cut the rotation into intervals on which the
// staircase does not change (test_event_catalogue). In every such interval the
// maintained staircase is advanced to one rational orientation and its steps (end
// vertices and oblique edge) are compared with choi::staircase at that orientation.
// Since the intervals cover the rotation, this compares the maintained staircase after
// every event. Every orientation at which the maintained staircase changed must also
// be a catalogue candidate.
#include "choi/maintained_staircase.hpp"
#include "event_catalogue.hpp"
#include "polygons.hpp"

#include <chrono>
#include <iostream>

using choi::Angle;
using choi::Rational;
using choi::RealRoot;

static long failures = 0, checks = 0;
static bool check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 20) std::cerr << "FAILED: " << what << "\n";
    return ok;
}

static void accumulate(choi::MaintainedStaircase::Stats& total, const choi::MaintainedStaircase::Stats& st) {
    for (int i = 0; i < choi::MaintainedStaircase::NumSrc; ++i) {
        total.accepted[i] += st.accepted[i];
        total.rejected[i] += st.rejected[i];
    }
    total.eta_jump += st.eta_jump;
    total.eta_tip_removed += st.eta_tip_removed;
    total.eta_edge += st.eta_edge;
    total.delta_nearer += st.delta_nearer;
    total.delta_nearer_tip += st.delta_nearer_tip;
    total.delta_farther += st.delta_farther;
    total.delta_edge += st.delta_edge;
    total.steps_built_at_ray_events += st.steps_built_at_ray_events;
    total.hinge_by_visibility += st.hinge_by_visibility;
    total.hinge_by_ray_shooting += st.hinge_by_ray_shooting;
    total.relabelled += st.relabelled;
}

static std::string show(const catalogue::Signature& s) {
    std::string o;
    for (const auto& [a, b, e] : s)
        o += "(" + std::to_string(a) + "," + std::to_string(b) + (e >= 0 ? ",e" + std::to_string(e) : "") + ")";
    return o;
}

int main(int argc, char** argv) {
    // Arguments (for debugging): number of polygons, then optionally one polygon and one vertex.
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 12;
    const int only_polygon = argc > 2 ? std::atoi(argv[2]) : -1;
    const int only_u = argc > 3 ? std::atoi(argv[3]) : -1;
    using MS = choi::MaintainedStaircase;
    MS::Stats total;
    long rotations = 0, samples = 0, events = 0, map_size = 0;
    const auto t0 = std::chrono::steady_clock::now();
    for (int s = 0; s < polygons; ++s) {
        if (only_polygon >= 0 && s != only_polygon) continue;
        const auto ring = s % 3 == 0 ? prs_test::star(7 + s % 6, s, 0.05)
                        : s % 3 == 1 ? prs_test::comb(1 + s % 2, s)
                                     : prs_test::spiral(2 + s % 3, s);
        const prs::SimplePolygon P(ring);
        const int n = P.size();
        const choi::EventMap M(P);
        map_size += M.size();
        std::vector<std::vector<std::vector<RealRoot>>> cat(4);
        for (int q = 0; q < 4; ++q) cat[q] = catalogue::candidates(P, q);
        for (int u = 0; u < n; ++u) {
            if (!P.is_reflex(u) || (only_u >= 0 && u != only_u)) continue;
            const std::string where = "polygon " + std::to_string(s) + " u " + std::to_string(u);
            try {
                MS ms(M, u);
                ++rotations;
                // Catalogue orientations strictly inside the rotation, in order.
                std::vector<Angle> bounds{ms.start()};
                for (int qq = ms.start().q; qq <= ms.end().q; ++qq)
                    for (const auto& t : cat[qq % 4][u]) {
                        const Angle a(qq, t);
                        if (a > ms.start() && a < ms.end()) bounds.push_back(a);
                    }
                bounds.push_back(ms.end());
                bool ok = true;
                for (size_t k = 0; k + 1 < bounds.size() && ok; ++k) {
                    const Angle th = choi::angle_between(bounds[k], bounds[k + 1]);
                    ms.advance_to(th);
                    catalogue::Signature got;
                    for (const auto& st : ms.steps()) got.emplace_back(st.a, st.b, st.oblique);
                    const auto ref = catalogue::signature(choi::staircase(P, u, th.quadrant(), th.t.rational_value()));
                    ++samples;
                    ok = check(got == ref, where + " at " + std::to_string(th.approx()) + " (interval " +
                                               std::to_string(k) + " of " + std::to_string(bounds.size() - 1) +
                                               "): maintained " + show(got) + " expected " + show(ref));
                    if (!ok) {
                        std::cerr << "  last events:";
                        const auto& ev = ms.events();
                        for (size_t i = ev.size() > 4 ? ev.size() - 4 : 0; i < ev.size(); ++i)
                            std::cerr << " " << ev[i].approx();
                        std::cerr << "\n";
                    }
                }
                if (ok) {
                    ms.advance_to(ms.end());
                    for (const Angle& a : ms.events())
                        if (!check(std::binary_search(bounds.begin(), bounds.end(), a), where + ": event at " +
                                                                                           std::to_string(a.approx()) +
                                                                                           " is not in the catalogue"))
                            break;
                }
                events += static_cast<long>(ms.events().size());
                accumulate(total, ms.stats());
            } catch (const std::exception& e) {
                check(false, where + ": " + e.what());
            }
        }
    }
    // Larger, spikier polygons, where steps between two tips occur often. The exhaustive
    // catalogue is too expensive here (its foot-based family is O(n^3) per vertex), so the
    // maintained staircase is compared at a rational orientation after every popped
    // candidate, i.e. between every two consecutive queue orientations.
    const int large = argc > 4 ? std::atoi(argv[4]) : 12;
    const int base = argc > 5 ? std::atoi(argv[5]) : 14;  // vertex count of the smallest large star
    for (int s = 0; s < large; ++s) {
        if (only_polygon >= 0 && 100 + s != only_polygon) continue;
        const auto ring = s % 6 == 4 ? prs_test::comb(3 + s % 2, 1000 + s)
                        : s % 6 == 5 ? prs_test::spiral(5 + s % 2, 1000 + s)
                                     : prs_test::star(base + 2 * (s % 4), 1000 + s, 0.05);
        const prs::SimplePolygon P(ring);
        const int n = P.size();
        const choi::EventMap M(P);
        map_size += M.size();
        for (int u = 0; u < n; ++u) {
            if (!P.is_reflex(u) || (only_u >= 0 && u != only_u)) continue;
            const std::string where = "large polygon " + std::to_string(100 + s) + " u " + std::to_string(u);
            try {
                MS ms(M, u);
                ++rotations;
                Angle prev = ms.start();
                bool ok = true;
                while (ok) {
                    const auto nxt = ms.peek();
                    const Angle until = nxt ? *nxt : ms.end();
                    if (prev < until) {
                        const Angle th = choi::angle_between(prev, until);
                        catalogue::Signature got;
                        for (const auto& st : ms.steps()) got.emplace_back(st.a, st.b, st.oblique);
                        const auto ref =
                            catalogue::signature(choi::staircase(P, u, th.quadrant(), th.t.rational_value()));
                        ++samples;
                        ok = check(got == ref, where + " at " + std::to_string(th.approx()) + ": maintained " +
                                                   show(got) + " expected " + show(ref));
                    }
                    if (!nxt) break;
                    prev = until;
                    while (ms.peek() && *ms.peek() == until) ms.process_next();
                }
                events += static_cast<long>(ms.events().size());
                accumulate(total, ms.stats());
            } catch (const std::exception& e) {
                check(false, where + ": " + e.what());
            }
        }
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "rotations " << rotations << ", events " << events << ", compared orientations " << samples
              << ", event map entries " << map_size << ", " << secs << " s\n";
    std::cout << "candidates popped (accepted / rejected):\n";
    for (int i = 0; i < MS::NumSrc; ++i)
        std::cout << "  " << MS::src_name(i) << ": " << total.accepted[i] << " / " << total.rejected[i] << "\n";
    std::cout << "ray events: eta(u) foot jumps farther " << total.eta_jump << ", first tip leaves "
              << total.eta_tip_removed << ", foot changes edge " << total.eta_edge << "; delta(u) foot jumps nearer "
              << total.delta_nearer << " (q becomes a tip " << total.delta_nearer_tip << "), farther " << total.delta_farther << ", foot changes edge "
              << total.delta_edge << "; steps taken from S(q) " << total.steps_built_at_ray_events << "\n";
    std::cout << "foot hinge edges queried: binary search on V(v) " << total.hinge_by_visibility
              << ", ray shooting from a foot " << total.hinge_by_ray_shooting << "\n";
    std::cout << "tree order labels relabelled: " << total.relabelled << "\n";
    std::cout << "test_maintained_staircase: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
