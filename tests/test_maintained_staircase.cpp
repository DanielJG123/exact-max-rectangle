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
#include <map>
#include <set>

using choi::Angle;
using choi::Rational;
using choi::RealRoot;
using choi::Dir;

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
    total.hinge_cache_hits += st.hinge_cache_hits;
    total.relabelled += st.relabelled;
    total.coincident += st.coincident;
    total.oblique_corrected += st.oblique_corrected;
    total.hinge_ray_outside += st.hinge_ray_outside;
}

static std::string show(const catalogue::Signature& s) {
    std::string o;
    for (const auto& [a, b, e] : s)
        o += "(" + std::to_string(a) + "," + std::to_string(b) + (e >= 0 ? ",e" + std::to_string(e) : "") + ")";
    return o;
}

// The EventMap's ball screen in build_C and build_L (issue #160) only drops roots that the
// exact tests reject: the map is the same, entry for entry, with it on and off.
static void check_ball_screen(const prs::SimplePolygon& P, const std::string& name) {
    choi::EventMap::ball_screen() = false;
    const choi::EventMap exact(P);
    choi::EventMap::ball_screen() = true;
    const choi::EventMap screened(P);
    const int n = P.size();
    auto same_c = [](const std::vector<choi::EventMap::CEntry>& x, const std::vector<choi::EventMap::CEntry>& y) {
        if (x.size() != y.size()) return false;
        for (size_t i = 0; i < x.size(); ++i)
            if (x[i].th != y[i].th || x[i].vertex != y[i].vertex || x[i].edge != y[i].edge) return false;
        return true;
    };
    auto same_l = [](const std::vector<choi::EventMap::LEntry>& x, const std::vector<choi::EventMap::LEntry>& y) {
        if (x.size() != y.size()) return false;
        for (size_t i = 0; i < x.size(); ++i)
            if (x[i].th != y[i].th || x[i].t != y[i].t || x[i].left_foot != y[i].left_foot) return false;
        return true;
    };
    long entries = 0;
    for (int a = 0; a < n; ++a)
        for (int b = 0; b < n; ++b) {
            if (a == b) continue;
            entries += static_cast<long>(exact.C(a, b).size());
            check(same_c(exact.C(a, b), screened.C(a, b)),
                  name + ": C(" + std::to_string(a) + ", " + std::to_string(b) + ") differs with the ball screen");
        }
    for (int p = 0; p < n; ++p) {
        if (!P.is_reflex(p)) continue;
        for (int e = 0; e < n; ++e) {
            entries += static_cast<long>(exact.L_left(p, e).size() + exact.L_down(p, e).size());
            check(same_l(exact.L_left(p, e), screened.L_left(p, e)) && same_l(exact.L_down(p, e), screened.L_down(p, e)),
                  name + ": L(" + std::to_string(p) + ", " + std::to_string(e) + ") differs with the ball screen");
        }
    }
    check(entries > 0, name + ": an empty event map");
}

int main(int argc, char** argv) {
    for (int s = 0; s < 30; ++s) {
        const auto ring = s % 3 == 0 ? prs_test::star(8 + s % 9, 100 + s, 0.05)
                        : s % 3 == 1 ? prs_test::comb(1 + s % 3, 100 + s)
                                     : prs_test::spiral(2 + s % 4, 100 + s);
        check_ball_screen(prs::SimplePolygon(ring), "ball screen polygon " + std::to_string(s));
    }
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
                check(ms.stats().recovered == 0, where + ": a handler check failed in general position (issue #3)");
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
    long lemma6_as_proof = 0, lemma6_with_vertex = 0, lemma6_foot = 0, lemma6_after_rise = 0, lemma6_after_ray = 0;
    struct Counts {
        long rotations = 0, max_events = 0, max_ray = 0;
    };
    std::map<int, Counts> lemma7;  // per vertex count n (Lemma 7: O(n^2) events, O(n) ray events)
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
                // Lemma 6: an edge that leaves a step (a, b) by a step event does not appear on the
                // staircase again until a_y has become larger than u_y. Checked in the form the test
                // corpora support (spec/03 3.6): such an edge comes back only after a has risen above
                // u, or after a ray event (whose shift events replace steps, so the step the proof
                // follows no longer exists). Edges are also counted by how they leave: as in the
                // proof (the oblique segment shrinks to a hinge inside P), or together with an
                // endpoint vertex that leaves the staircase at the same event, a case the proof does
                // not cover.
                struct Watch {
                    int a;     // upper end of the step it left
                    Angle th;  // when it left
                };
                std::map<int, Watch> watch;
                Angle last_ray = ms.start();  // orientation of the last ray event
                auto obliques = [&] {
                    std::map<int, int> m;  // oblique edge -> upper end of its step
                    for (const auto& st : ms.steps())
                        if (st.oblique >= 0) m[st.oblique] = st.a;
                    return m;
                };
                // Vertex a crosses u's horizontal line at some orientation in (from, to].
                auto crosses = [&](int a, const Angle& from, const Angle& to) {
                    for (Dir d : {Dir::PlusX, Dir::MinusX}) {
                        const Angle h = choi::alignment_angle(P.vertex(u), P.vertex(a), d);
                        for (int k = from.q / 4 - 1; k <= to.q / 4 + 1; ++k)
                            if (h.shifted(k) > from && h.shifted(k) <= to) return true;
                    }
                    return false;
                };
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
                    const auto before = obliques();
                    std::set<int> ext_before;
                    for (const auto& st : ms.steps())
                        for (int w : {st.a, st.b})
                            if (w >= 0) ext_before.insert(w);
                    while (ms.peek() && *ms.peek() == until) ms.process_next();
                    if (ms.events().empty() || ms.events().back() != until) continue;
                    const auto after = obliques();
                    const int src = ms.last_change_source();
                    const bool ray_event = src == MS::RayEta || src == MS::RayDelta;
                    for (const auto& [e, a] : after) {
                        if (before.count(e)) continue;
                        auto w = watch.find(e);
                        if (w == watch.end()) continue;
                        if (crosses(w->second.a, w->second.th, until)) {
                            ++lemma6_after_rise;
                        } else if (ray_event || last_ray > w->second.th) {
                            ++lemma6_after_ray;
                        } else {
                            ok = check(false, where + ": edge " + std::to_string(e) + " left a step with upper end " +
                                                  std::to_string(w->second.a) + " at " +
                                                  std::to_string(w->second.th.approx()) + " and reappeared at " +
                                                  std::to_string(until.approx()) + " by " + MS::src_name(src) +
                                                  ", before that vertex rose above u and with no ray event between "
                                                  "(Lemma 6)") &&
                                 ok;
                        }
                        watch.erase(w);
                    }
                    if (ray_event) {
                        last_ray = until;
                        continue;
                    }
                    for (const auto& [e, a] : before) {
                        if (after.count(e)) continue;
                        bool with_vertex = false;  // an endpoint of e left the staircase at this event
                        for (int w : {e, P.next(e)})
                            if (ext_before.count(w) && !ms.is_extremal(w)) with_vertex = true;
                        ++(with_vertex ? lemma6_with_vertex : lemma6_as_proof);
                        if (a >= 0) watch[e] = {a, until};
                        else ++lemma6_foot;  // upper end eta-bar(u): the lemma is about a vertex
                    }
                }
                events += static_cast<long>(ms.events().size());
                const long ray = ms.stats().accepted[MS::RayEta] + ms.stats().accepted[MS::RayDelta];
                const long ev = static_cast<long>(ms.events().size());
                if (ev > lemma7[n].max_events) lemma7[n].max_events = ev;
                if (ray > lemma7[n].max_ray) lemma7[n].max_ray = ray;
                ++lemma7[n].rotations;
                check(ms.stats().recovered == 0, where + ": a handler check failed in general position (issue #3)");
                accumulate(total, ms.stats());
            } catch (const std::exception& e) {
                check(false, where + ": " + e.what());
            }
        }
    }
    // Issue #3: collinear ray events rebuild the staircase and reuse the polygon-wide collinearity
    // flag from EventMap (also exercises the ray-collinearity cache under -funsigned-char).
    // Only run on unfiltered invocations so top-vertex selectors for other polygons don't filter
    // this fixed fixture.
    if (only_polygon < 0 && only_u < 0) {
        const prs::SimplePolygon P(
            std::vector<prs::Point>{{5, 1}, {2, 2}, {0, 1}, {0, 3}, {-3, 4}, {-4, 1}, {-2, -1}, {0, -2}, {1, -4}, {3, -2}, {3, 0}});
        const choi::EventMap M(P);
        check(M.has_collinear_triple(), "collinear regression: EventMap did not flag collinear triple");
        long col_gaps = 0, col_rebuilt = 0;
        for (int u = 0; u < P.size(); ++u) {
            if (!P.is_reflex(u)) continue;
            MS ms(M, u);
            Angle prev = ms.start();
            for (;;) {
                const auto nxt = ms.peek();
                const Angle until = nxt ? *nxt : ms.end();
                if (prev < until) {
                    const Angle th = choi::angle_between(prev, until);
                    if (th.t.is_rational()) {
                        catalogue::Signature got;
                        for (const auto& st : ms.steps()) got.emplace_back(st.a, st.b, st.oblique);
                        const auto ref = catalogue::signature(choi::staircase(P, M.V(u), u, th.quadrant(), th.t.rational_value()));
                        ++col_gaps;
                        check(got == ref, "collinear regression u " + std::to_string(u) + ": staircase mismatch");
                    }
                }
                if (!nxt) break;
                prev = until;
                while (ms.peek() && *ms.peek() == until) ms.process_next();
            }
            col_rebuilt += ms.stats().rebuilt;
        }
        check(col_gaps > 0 && col_rebuilt > 0, "collinear regression: expected collinear ray rebuilds");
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
              << ", ray shooting from a foot " << total.hinge_by_ray_shooting << "; (edge, chart) hinge lists reused "
              << total.hinge_cache_hits << "\n";
    std::cout << "tree order labels relabelled: " << total.relabelled << "\n";
    std::cout << "coincident candidates " << total.coincident << ", oblique edges corrected just after an event "
              << total.oblique_corrected << ", hinge rays leaving P at once " << total.hinge_ray_outside << "\n";
    std::cout << "Lemma 6 (larger polygons): edges leaving a step by a step event: " << lemma6_as_proof
              << " as in its proof (shrinking to a hinge), " << lemma6_with_vertex
              << " together with an endpoint vertex; " << lemma6_foot
              << " of these from a step whose upper end is the foot (not watched)\n";
    std::cout << "  reappearances: after the upper end rose above u " << lemma6_after_rise
              << ", after a ray event (none otherwise, or a failure is reported) " << lemma6_after_ray << "\n";
    std::cout << "Lemma 7 (larger polygons), per n: rotations, max events per rotation (/ n^2), max ray events (/ n)\n";
    for (const auto& [nn, c] : lemma7)
        std::cout << "  n " << nn << ": " << c.rotations << ", " << c.max_events << " ("
                  << static_cast<double>(c.max_events) / (nn * nn) << "), " << c.max_ray << " ("
                  << static_cast<double>(c.max_ray) / nn << ")\n";
    std::cout << "test_maintained_staircase: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
