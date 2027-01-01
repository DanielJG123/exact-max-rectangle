// Type F (journal Section 7) against brute force.
//
// The brute force does not use the events: it enumerates every DS of type F (F1: ordered
// distinct edges e1, e2, el with each of the three placements of c; F2: e1, e2, el, er)
// and, in each chart, isolates the roots of every polynomial at which the feasibility of
// Gamma_theta(Z) can change (a vertex on the line of a side, a corner on the line of an
// edge, a corner at an end of its edge, a degenerate side). Feasibility is tested once
// between consecutive roots, at a rational orientation. On each feasible interval it
// takes the local maxima of the area (maximal configurations), and at each end of a
// feasible interval where a corner is at an end vertex of its edge, a breaking
// configuration. Checks:
// - the maximal configurations found by TypeF::run() equal the brute force's (same DS,
//   same orientation, exactly);
// - every brute-force BC is among run()'s BCs;
// - the largest area of run() is at least the brute force's over these;
// - at rational samples, TypeF::feasible agrees with an independent test (corners on
//   their edges, the four sides inside P by pedestrian-ray-shooting), and no feasible
//   sample has a larger area than the largest local maximum or interval end of its DS;
// - at every feasibility check, of run() and of the brute force, the ray-shooting test
//   (algebraic coordinates) agrees with the earlier O(n) scan in Q(t*) (cross-check mode).
#include "choi/general_position.hpp"
#include "choi/staircase.hpp"
#include "choi/type_f.hpp"
#include "polygons.hpp"

#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>

using choi::Angle;
using choi::FDS;
using choi::Frac;
using choi::Poly;
using choi::Rational;
using choi::RealRoot;
using choi::operator*;
using choi::operator-;
using choi::operator+;

static long failures = 0, checks = 0;
static bool check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 20) std::cerr << "FAILED: " << what << "\n";
    return ok;
}

// The k-th sample orientation, k^2 / 9 + 1 / 991, in canonical form. gmpxx does not reduce
// a quotient built from two integers, and GMP's comparisons need canonical operands; an
// unreduced sample made exact comparisons fail spuriously in test_pattern_reference
// (spec/07 7.3).
static Rational sample_t(int k) {
    Rational t = Rational(k * k, 9) + Rational(1, 991);
    t.canonicalize();
    return t;
}
// Regression: every sample used is canonical.
static void check_samples_canonical() {
    for (int k = 0; k < 12; ++k) {
        const Rational t = sample_t(k);
        Rational c = t;
        c.canonicalize();
        check(t.get_num() == c.get_num() && t.get_den() == c.get_den(), "sample " + std::to_string(k) + " is not canonical");
    }
}
static std::string show(const FDS& Z) {
    return "{e1 " + std::to_string(Z.e1) + ", e2 " + std::to_string(Z.e2) + ", el " + std::to_string(Z.el) + ", er " +
           std::to_string(Z.er) + ", shape " + std::to_string(static_cast<int>(Z.shape)) + "}";
}

using Key = std::pair<FDS, std::pair<int, RealRoot>>;  // DS, (chart, t)
static bool key_less(const Key& a, const Key& b) {
    if (a.first < b.first) return true;
    if (b.first < a.first) return false;
    if (a.second.first != b.second.first) return a.second.first < b.second.first;
    return a.second.second < b.second.second;
}

// An F2 rectangle has a contact on every corner, so it is the same rectangle under the
// four labellings a quarter turn apart: at chart q + 1 (same t), the top-left corner is the
// old bottom-left, the top-right the old top-left, and so on. Keys use the smallest.
static Key canon(Key k) {
    if (!k.first.f2()) return k;
    Key best = k;
    for (int r = 0; r < 3; ++r) {
        const FDS& Z = k.first;
        k.first = FDS{Z.el, Z.e1, Z.er, Z.e2, FDS::Fixed};
        k.second.first = (k.second.first + 1) % 4;
        if (key_less(k, best)) best = k;
    }
    return best;
}

struct Brute {
    std::vector<Key> mc, bc;
    std::optional<RealRoot> best;
    long ds = 0, feasible_ds = 0;
};

static std::vector<RealRoot> roots_of(const std::vector<Poly>& ps) {
    std::vector<RealRoot> rs{RealRoot(Rational(0))};
    std::set<Poly> seen;
    for (Poly p : ps) {
        p = choi::trim(p);
        if (p.size() < 2) continue;
        const Rational lead = p.back();
        for (auto& c : p) c /= lead;
        if (!seen.insert(p).second) continue;
        for (auto& x : RealRoot::real_roots(p))
            if (x > RealRoot(Rational(0))) rs.push_back(x);
    }
    std::sort(rs.begin(), rs.end());
    rs.erase(std::unique(rs.begin(), rs.end()), rs.end());
    return rs;
}
static Rational sample(const std::vector<RealRoot>& rs, size_t i) {
    return i + 1 == rs.size() ? choi::rational_between(rs[i], RealRoot(Rational(static_cast<long>(rs[i].approx()) + 2)))
                              : choi::rational_between(rs[i], rs[i + 1]);
}

// Independent feasibility at a rational orientation: corners on their closed edges by
// rational arithmetic, sides inside P by ray shooting.
static bool independent(const choi::TypeF& F, const prs::RayShooter& R, const FDS& Z, int q, const Rational& t) {
    const prs::SimplePolygon& P = F.polygon();
    const auto r = F.rect(Z, q);
    for (const Frac* f : {&r.L, &r.B, &r.R, &r.T})
        if (choi::fdetail::eval(f->D, t) == 0) return false;
    auto ev = [&](const Frac& f) { return Rational(choi::fdetail::eval(f.N, t) / choi::fdetail::eval(f.D, t)); };
    const Rational L = ev(r.L), B = ev(r.B), Rr = ev(r.R), T = ev(r.T);
    if (!(L < Rr && B < T)) return false;
    auto on_edge = [&](int e, const Rational& x, const Rational& y) {
        const auto a = choi::local_coordinates(P.vertex(e), q, t), b = choi::local_coordinates(P.vertex(P.next(e)), q, t);
        return (b.x - a.x) * (y - a.y) - (b.y - a.y) * (x - a.x) == 0 &&
               (x - a.x) * (b.x - a.x) + (y - a.y) * (b.y - a.y) >= 0 &&
               (x - b.x) * (a.x - b.x) + (y - b.y) * (a.y - b.y) >= 0;
    };
    if (!on_edge(Z.e1, L, T) || !on_edge(Z.e2, Rr, T) || !on_edge(Z.el, L, B)) return false;
    if (Z.f2() && !on_edge(Z.er, Rr, B)) return false;
    const prs::Point w[4] = {choi::world_of(L, B, q, t), choi::world_of(Rr, B, q, t), choi::world_of(Rr, T, q, t),
                             choi::world_of(L, T, q, t)};
    for (int i = 0; i < 4; ++i) {
        try {
            if (!R.segment_inside(w[i], w[(i + 1) % 4])) return false;
        } catch (const std::invalid_argument&) {
            return false;
        }
    }
    return true;
}

static Brute brute(const choi::TypeF& F, const prs::RayShooter& R, const std::string& name) {
    const prs::SimplePolygon& P = F.polygon();
    const int n = P.size();
    Brute out;
    std::vector<FDS> all;
    for (int a = 0; a < n; ++a)
        for (int b = 0; b < n; ++b)
            for (int c = 0; c < n; ++c) {
                if (a == b || a == c || b == c) continue;
                for (auto s : {FDS::Mid, FDS::EndA, FDS::EndB, FDS::ElA, FDS::ElB, FDS::E2A, FDS::E2B})
                    if (F.canonical(FDS{a, b, c, -1, s}) == FDS{a, b, c, -1, s}) all.push_back(FDS{a, b, c, -1, s});
                for (int d = 0; d < n; ++d)
                    if (d != a && d != b && d != c) all.push_back(FDS{a, b, c, d, FDS::Fixed});
            }
    // Debugging: CHOI_F_ONLY="e1,e2,el,er" checks that DS only (er -1 for F1).
    std::optional<std::array<int, 4>> only;
    if (const char* o = std::getenv("CHOI_F_ONLY")) {
        std::array<int, 4> v{};
        if (std::sscanf(o, "%d,%d,%d,%d", &v[0], &v[1], &v[2], &v[3]) == 4) only = v;
    }
    for (const FDS& Z : all) {
        if (only && (Z.e1 != (*only)[0] || Z.e2 != (*only)[1] || Z.el != (*only)[2] || Z.er != (*only)[3])) continue;
        ++out.ds;
        bool any = false;
        std::optional<RealRoot> zbest;  // over every local maximum and interval end
        std::vector<std::pair<int, Rational>> feasible_samples;
        // Feasibility of the first gap (from t = 0) and the last (to infinity) of each chart.
        bool first_feas[4] = {false, false, false, false}, last_feas[4] = {false, false, false, false};
        for (int q = 0; q < 4; ++q) {
            const auto r = F.rect(Z, q);
            using namespace choi::fdetail;
            std::vector<Poly> stage1 = F.bc_polys(Z, q);
            for (const Frac& f : {sub(r.R, r.L), sub(r.T, r.B)}) stage1.push_back(f.N), stage1.push_back(f.D);
            for (const Frac* f : {&r.L, &r.B, &r.R, &r.T, &r.s}) stage1.push_back(f->D);
            {
                const auto rs = roots_of(stage1);
                bool ok = false;
                for (size_t i = 0; i < rs.size() && !ok; ++i) {
                    const Rational t = sample(rs, i);
                    // Contacts only: sides positive and corners on their edges.
                    auto ev = [&](const Frac& f) -> std::optional<Rational> {
                        const Rational d = eval(f.D, t);
                        if (d == 0) return std::nullopt;
                        return eval(f.N, t) / d;
                    };
                    const auto L = ev(r.L), B = ev(r.B), Rr = ev(r.R), T = ev(r.T);
                    ok = L && B && Rr && T && *L < *Rr && *B < *T;
                }
                if (!ok) continue;
            }
            std::vector<Poly> full = stage1;
            std::vector<choi::LocalLin> V;
            for (int i = 0; i < n; ++i) V.push_back(F.V(i, q));
            for (int w = 0; w < n; ++w) {
                for (const Frac* s : {&r.L, &r.R}) full.push_back(sub(choi::frac(V[w].X), *s).N);
                for (const Frac* s : {&r.B, &r.T}) full.push_back(sub(choi::frac(V[w].Y), *s).N);
            }
            const std::pair<const Frac*, const Frac*> corners[4] = {{&r.L, &r.B}, {&r.R, &r.B}, {&r.L, &r.T}, {&r.R, &r.T}};
            for (int e = 0; e < n; ++e)
                for (const auto& [cx, cy] : corners) full.push_back(choi::corner_on_line(*cx, *cy, V[e], V[P.next(e)]));
            const auto rs = roots_of(full);
            const Frac A = F.area(Z, q);
            const Poly g = choi::trim(choi::derivative(A.N) * A.D - A.N * choi::derivative(A.D));
            const auto bcs = F.bc_polys(Z, q);
            auto is_bc = [&](const RealRoot& x) {
                for (const Poly& p : bcs)
                    if (choi::trim(p).size() >= 2 && choi::sign_at(p, x) == 0) return true;
                return false;
            };
            std::vector<char> feas(rs.size());
            for (size_t i = 0; i < rs.size(); ++i) {
                const Rational t = sample(rs, i);
                feas[i] = F.feasible(Z, q, RealRoot(t));
                if (feas[i]) feasible_samples.push_back({q, t});
            }
            first_feas[q] = feas.front();
            last_feas[q] = feas.back();
            for (size_t i = 0; i < rs.size(); ++i) {
                if (!feas[i]) continue;
                any = true;
                const bool last = i + 1 == rs.size();
                auto upd = [&](const RealRoot& v) {
                    if (!zbest || v > *zbest) zbest = v;
                };
                // Interior critical points that are local maxima.
                if (!g.empty())
                    for (const auto& x : RealRoot::real_roots(g)) {
                        if (!(x > rs[i]) || (!last && !(x < rs[i + 1]))) continue;
                            if (!(choi::TypeF::sign_before(g, x) > 0 && choi::sign_after(g, x) < 0)) continue;
                        if (choi::sign_at(A.D, x) == 0) continue;
                        const RealRoot v = choi::value_at(A, x).to_root();
                        upd(v);
                        if (F.active(Z, q, x)) out.mc.push_back({Z, {q, x}});
                    }
                // Interval ends.
                for (int side = 0; side < 2; ++side) {
                    if (side == 1 && last) break;
                    const RealRoot& x = side == 0 ? rs[i] : rs[i + 1];
                    if (side == 0 && x == RealRoot(Rational(0))) continue;  // chart boundary
                    const bool other = side == 0 ? (i > 0 && feas[i - 1]) : feas[i + 1];
                    if (other) continue;
                    if (choi::sign_at(A.D, x) == 0 || choi::sign_at(A.N, x) == 0) continue;  // no rectangle
                    upd(choi::value_at(A, x).to_root());
                    if (is_bc(x) && F.active(Z, q, x)) out.bc.push_back({Z, {q, x}});
                }
            }
        }
        // Ends at chart boundaries: t = 0 of chart q is the end of chart q - 1. It is a real
        // end when the gap on the other side of it is infeasible.
        for (int q = 0; q < 4; ++q) {
            const int prev = (q + 3) % 4;
            if (first_feas[q] && last_feas[prev]) {
                // Feasible on both sides: t = 0 is an interior point, and a stationary maximum
                // there counts (review 4 and 5: the octagon's F2 maximum). Chart q's formulas
                // extend to t < 0 as the same family, which TypeF::sign_before samples.
                const RealRoot zero(Rational(0));
                const Frac A = F.area(Z, q);
                const Poly g = choi::trim(choi::derivative(A.N) * A.D - A.N * choi::derivative(A.D));
                if (g.size() >= 2 && choi::sign_at(g, zero) == 0 && choi::sign_at(A.D, zero) != 0 &&
                    choi::TypeF::sign_before(g, zero) > 0 && choi::sign_after(g, zero) < 0) {
                    const RealRoot v = choi::value_at(A, zero).to_root();
                    if (!zbest || v > *zbest) zbest = v;
                    if (F.active(Z, q, zero)) out.mc.push_back({Z, {q, zero}});
                }
                continue;
            }
            if (first_feas[q] == last_feas[prev]) continue;
            const RealRoot zero(Rational(0));
            const Frac A = F.area(Z, q);
            if (choi::sign_at(A.D, zero) == 0 || choi::sign_at(A.N, zero) == 0) continue;
            const RealRoot v = choi::value_at(A, zero).to_root();
            if (!zbest || v > *zbest) zbest = v;
            bool bc = false;
            for (const Poly& p : F.bc_polys(Z, q))
                if (choi::trim(p).size() >= 2 && choi::sign_at(p, zero) == 0) bc = true;
            if (bc && F.active(Z, q, zero)) out.bc.push_back({Z, {q, zero}});
        }
        if (!any) continue;
        ++out.feasible_ds;
        // Independent feasibility and the area bound at the samples (and some more).
        for (const auto& [q, t] : feasible_samples) {
            check(independent(F, R, Z, q, t), name + " " + show(Z) + ": feasible sample rejected by ray shooting");
            const Rational a = *[&]() -> std::optional<Rational> {
                const Frac A = F.area(Z, q);
                return choi::fdetail::eval(A.N, t) / choi::fdetail::eval(A.D, t);
            }();
            check(zbest && !(RealRoot(a) > *zbest), name + " " + show(Z) + ": a feasible sample beats every maximum");
        }
        for (int q = 0; q < 4; ++q)
            for (int k = 0; k < 12; ++k) {
                const Rational t = sample_t(k);
                check(F.feasible(Z, q, RealRoot(t)) == independent(F, R, Z, q, t),
                      name + " " + show(Z) + ": feasibility differs from ray shooting");
            }
    }
    for (const auto* v : {&out.mc, &out.bc})
        for (const auto& k : *v) {
            const RealRoot a = choi::value_at(F.area(k.first, k.second.first), k.second.second).to_root();
            if (!out.best || a > *out.best) out.best = a;
        }
    return out;
}

int main(int argc, char** argv) {
    long shots_opt_compared = 0, shots_reference = 0;
    long staged_pruned = 0, staged_diagonal = 0, staged_total = 0;
    long diagonal_skips = 0;
    check_samples_canonical();
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 8;
    const int only_polygon = argc > 2 ? std::atoi(argv[2]) : -1;  // debugging
    const auto t0 = std::chrono::steady_clock::now();
    long mcs = 0, bcs = 0, ds = 0, feasible_ds = 0, events1 = 0, events2 = 0, cand2 = 0, shots = 0, found_ds = 0;
    long fchecks = 0, fshots = 0, ffaces = 0, fmax = 0, all_checks = 0, disagreements = 0;
    long arb_rejections = 0, arb_disagreements = 0;
    long trace_chart_boundary_events = 0, trace_coincident_events = 0;
    auto compare_with_reference = [&](const prs::RayShooter& R, const std::string& name,
                                      const choi::TypeF& F, const std::vector<choi::FCandidate>& got,
                                      choi::TypeF::GenerationTrace trace_opt) {
        choi::TypeF Ref(R);
        Ref.set_reference_generation(true);
        choi::TypeF::GenerationTrace trace_ref;
        Ref.set_generation_trace(&trace_ref);
        std::vector<choi::FCandidate> ref;
        try {
            ref = Ref.run();
        } catch (const std::exception& e) {
            check(false, name + " (reference generation): " + e.what());
        }
        const auto& a = F.stats();
        const auto& b = Ref.stats();
        check(a.ds == b.ds && a.case1_candidates == b.case1_candidates && a.case1_events == b.case1_events &&
                  a.case2_candidates == b.case2_candidates && a.case2_events == b.case2_events,
              name + ": the generator's DSs or event counts differ from the reference generator's");
        auto sort_trace = [](choi::TypeF::GenerationTrace& tr) {
            std::sort(tr.case1_events.begin(), tr.case1_events.end());
            std::sort(tr.case2_candidates.begin(), tr.case2_candidates.end());
            std::sort(tr.case2_events.begin(), tr.case2_events.end());
        };
        sort_trace(trace_opt);
        sort_trace(trace_ref);
        check(trace_opt.ds == trace_ref.ds,
              name + ": exact generated determining-set identities differ from the reference generator's");
        check(trace_opt.case1_events == trace_ref.case1_events,
              name + ": exact case (1) event keys differ from the reference generator's");
        check(trace_opt.case2_candidates == trace_ref.case2_candidates,
              name + ": exact case (2) candidate keys differ from the reference generator's");
        check(trace_opt.case2_events == trace_ref.case2_events,
              name + ": exact case (2) event keys differ from the reference generator's");
        // Count chart-boundary events (t == 0) and coincident events (equal orientation across events).
        const RealRoot zero(Rational(0));
        std::vector<Angle> all_event_angles;
        for (const auto& ev : trace_opt.case1_events) {
            if (ev.th.t == zero) ++trace_chart_boundary_events;
            all_event_angles.push_back(ev.th);
        }
        for (const auto& ev : trace_opt.case2_events) {
            if (ev.th.t == zero) ++trace_chart_boundary_events;
            all_event_angles.push_back(ev.th);
        }
        std::sort(all_event_angles.begin(), all_event_angles.end());
        for (size_t i = 1; i < all_event_angles.size(); ++i)
            if (all_event_angles[i] == all_event_angles[i - 1]) ++trace_coincident_events;
        auto keys = [](const std::vector<choi::FCandidate>& v) {
            std::vector<Key> k;
            for (const auto& c : v) k.push_back(canon({c.Z, {c.th.quadrant(), c.th.t}}));
            std::sort(k.begin(), k.end(), key_less);
            return k;
        };
        const auto ka = keys(got), kb = keys(ref);
        bool same = ka.size() == kb.size();
        for (size_t i = 0; same && i < ka.size(); ++i) same = !key_less(ka[i], kb[i]) && !key_less(kb[i], ka[i]);
        check(same, name + ": the candidates differ from the reference generator's");
        // Issue #101: parallel generate() (4 threads) matches the 1-thread and reference traces and candidates.
        choi::TypeF Par(R);
        choi::TypeF::GenerationTrace trace_par;
        Par.set_generation_trace(&trace_par);
        std::vector<choi::FCandidate> par;
        try {
            par = Par.run(nullptr, nullptr, 4);
        } catch (const std::exception& e) {
            check(false, name + " (4-thread generation): " + e.what());
        }
        const auto& p = Par.stats();
        check(p.ds == a.ds && p.case1_candidates == a.case1_candidates && p.case1_events == a.case1_events &&
                  p.case2_candidates == a.case2_candidates && p.case2_events == a.case2_events,
              name + ": 4-thread generator DSs or event counts differ from 1-thread");
        sort_trace(trace_par);
        check(trace_par.ds == trace_opt.ds, name + ": 4-thread generated DS identities differ from 1-thread");
        check(trace_par.case1_events == trace_opt.case1_events,
              name + ": 4-thread case (1) event keys differ from 1-thread");
        check(trace_par.case2_candidates == trace_opt.case2_candidates,
              name + ": 4-thread case (2) candidate keys differ from 1-thread");
        check(trace_par.case2_events == trace_opt.case2_events,
              name + ": 4-thread case (2) event keys differ from 1-thread");
        const auto kp = keys(par);
        bool same_par = kp.size() == ka.size();
        for (size_t i = 0; same_par && i < kp.size(); ++i) same_par = !key_less(kp[i], ka[i]) && !key_less(ka[i], kp[i]);
        check(same_par, name + ": 4-thread candidates differ from 1-thread");
        shots_opt_compared += a.shots;
        shots_reference += b.shots;
    };
    {
        // PR #182 review (Codex): the left-foot alignment of vertices 4 and 3 is, up to a constant,
        // t^2 - 3 e t + e^2 with e = 2^-1100. Both roots are positive but below the least double,
        // and were dropped because their rounded lower bound is 0.
        Rational e(1);
        for (int i = 0; i < 1100; ++i) e /= 2;
        using Q = Rational;
        const prs::RayShooter R(std::vector<prs::Point>{{0, 0}, {Q(19, 10), 0}, {2, Q(1, 4)}, {e * e, Q(1, 2) - 3 * e},
                                                        {1, Q(1, 2)}, {Q(9, 4), Q(3, 4)}, {Q(5, 2), Q(6, 5)}, {0, 1}});
        choi::TypeF F(R);
        choi::TypeF::GenerationTrace trace;
        F.set_generation_trace(&trace);
        const auto got = F.run();
        compare_with_reference(R, "tiny alignment roots (PR #182 review)", F, got, std::move(trace));
    }
    // After the generated polygons: review 4's octagon, whose largest rectangle is an F2
    // stationary maximum exactly at a chart boundary (area 16000000).
    const prs_test::Ring octagon{{-2003, -1998}, {-1997, -2002}, {1995, -2006}, {2005, -1994},
                                 {2001, 1998},   {1999, 2002},   {-1993, 2006}, {-2007, 1994}};
    for (int s = 0; s <= polygons; ++s) {
        // Small polygons: the brute force has n^4 F2 sets. Nearly convex stars have many
        // F rectangles; spiky ones and combs have reflex vertices in the way.
        const auto ring = s == polygons ? octagon
                          : s % 3 == 0  ? prs_test::star(6 + s % 3, 400 + s, 0.8)
                          : s % 3 == 1  ? prs_test::star(7 + s % 2, 400 + s, 0.3)
                                        : prs_test::comb(1, 400 + s);
        if (only_polygon >= 0 && s != only_polygon) continue;
        const std::string name = s == polygons ? "review 4 octagon" : "polygon " + std::to_string(s);
        const prs::RayShooter R(ring);
        choi::TypeF F(R);
        F.set_cross_check(true);
        choi::TypeF::GenerationTrace trace_opt;
        F.set_generation_trace(&trace_opt);
        std::vector<choi::FCandidate> got;
        try {
            got = F.run();
        } catch (const std::exception& e) {
            check(false, name + ": " + e.what());
            continue;
        }
        // Issue #50: exact DS identities, event keys, and final candidates equal the reference generator's.
        compare_with_reference(R, name, F, got, std::move(trace_opt));
        events1 += F.stats().case1_events;
        events2 += F.stats().case2_events;
        cand2 += F.stats().case2_candidates;
        shots += F.stats().shots;
        found_ds += F.stats().ds;
        fchecks += F.stats().feasibility_checks;  // run()'s, at algebraic orientations
        fshots += F.stats().feasibility_shots;
        ffaces += F.stats().feasibility_faces;
        fmax = std::max(fmax, F.stats().feasibility_max_faces);
        const Brute B = brute(F, R, name);
        all_checks += F.stats().feasibility_checks;
        disagreements += F.stats().scan_disagreements;
        arb_rejections += F.stats().arb_filter_rejections;
        arb_disagreements += F.stats().arb_filter_disagreements;
        check(F.stats().scan_disagreements == 0, name + ": " + std::to_string(F.stats().scan_disagreements) +
                                                     " feasibility checks differ between ray shooting and the scan");
        check(F.stats().arb_filter_disagreements == 0, name + ": " + std::to_string(F.stats().arb_filter_disagreements) +
                                                           " ArbFilterFT rejections disagreed with exact feasibility");
        ds += B.ds;
        feasible_ds += B.feasible_ds;
        std::vector<Key> gmc, gbc;
        std::optional<RealRoot> gbest;
        for (const auto& c : got) {
            (c.bc ? gbc : gmc).push_back({c.Z, {c.th.quadrant(), c.th.t}});
            if (!gbest || c.area > *gbest) gbest = c.area;
        }
        auto norm = [](std::vector<Key> v) {
            for (auto& k : v) k = canon(k);
            std::sort(v.begin(), v.end(), key_less);
            v.erase(std::unique(v.begin(), v.end(), [](const Key& a, const Key& b) { return !key_less(a, b) && !key_less(b, a); }),
                    v.end());
            return v;
        };
        const auto a = norm(gmc), b = norm(B.mc), c = norm(gbc), d = norm(B.bc);
        mcs += static_cast<long>(b.size());
        bcs += static_cast<long>(d.size());
        bool same = a.size() == b.size();
        for (size_t i = 0; same && i < a.size(); ++i) same = !key_less(a[i], b[i]) && !key_less(b[i], a[i]);
        if (!check(same, name + ": maximal configurations differ (run " + std::to_string(a.size()) + ", brute force " +
                             std::to_string(b.size()) + ")")) {
            for (const auto& k : b)
                if (!std::binary_search(a.begin(), a.end(), k, key_less))
                    std::cerr << "  missing " << show(k.first) << " q " << k.second.first << " t " << k.second.second.approx() << "\n";
            for (const auto& k : a)
                if (!std::binary_search(b.begin(), b.end(), k, key_less))
                    std::cerr << "  extra " << show(k.first) << " q " << k.second.first << " t " << k.second.second.approx() << "\n";
        }
        long missing_bc = 0;
        for (const auto& k : d)
            if (!std::binary_search(c.begin(), c.end(), k, key_less)) {
                if (++missing_bc <= 3)
                    std::cerr << "  BC missing " << show(k.first) << " q " << k.second.first << " t " << k.second.second.approx() << "\n";
            }
        check(missing_bc == 0, name + ": " + std::to_string(missing_bc) + " brute-force BCs not found by run()");
        check(!B.best || (gbest && !(*gbest < *B.best)), name + ": run()'s largest area is below the brute force's");
        // Issue #52: the bounds (with F1's pinned corner) stay upper bounds: every candidate's
        // squared area is at most its DS's bound and its chart's bound.
        for (const auto& c : got) {
            const choi::FieldValue a2 = choi::FieldValue::generator(c.area) * choi::FieldValue::generator(c.area);
            check(!(choi::FieldValue(F.area_bound_sq(c.Z)) < a2), name + ": a candidate exceeds its DS's area bound");
            check(!(choi::FieldValue(F.chart_bound_sq(c.Z, ((c.th.quadrant() % 4) + 4) % 4)) < a2),
                  name + ": a candidate exceeds its chart's bound");
        }
        diagonal_skips += F.stats().diagonal_skips;
        // Issue #49: the staged bounds equal the direct ones, and a pruned run with the floor at
        // the best area keeps every candidate of that area (ties) and finds nothing larger.
        {
            choi::TypeF G(R);
            check(G.staged_bound_mismatches() == 0, name + ": staged bounds differ from area_bound_sq");
            if (gbest) {
                choi::TypeF H(R);
                std::vector<Key> want, have;
                for (const auto& c : got)
                    if (!(c.area < *gbest)) want.push_back(canon({c.Z, {c.th.quadrant(), c.th.t}}));
                for (const auto& c : H.run(nullptr, &*gbest))
                    if (!(c.area < *gbest)) have.push_back(canon({c.Z, {c.th.quadrant(), c.th.t}}));
                for (auto* v : {&want, &have}) {
                    std::sort(v->begin(), v->end(), key_less);
                    v->erase(std::unique(v->begin(), v->end(), [](const Key& x, const Key& y) { return !key_less(x, y) && !key_less(y, x); }),
                             v->end());
                }
                bool same = want.size() == have.size();
                for (size_t i = 0; same && i < want.size(); ++i) same = !key_less(want[i], have[i]) && !key_less(have[i], want[i]);
                check(same, name + ": the pruned run (floor at the best area) loses or adds a best candidate");
                check(H.stats().pruned_diagonal == F.stats().diagonal_skips && H.stats().diagonal_skips == 0,
                      name + ": staged diagonal rejections should be counted in pruned_diagonal, not re-skipped in evaluate()");
                staged_diagonal += H.stats().pruned_diagonal;
                staged_pruned += H.stats().pruned_diagonal + H.stats().pruned_distance + H.stats().pruned_triangle +
                                 H.stats().pruned_charts;
                staged_total += H.stats().ds;
            }
        }
    }
    // Issue #52: touching diagonal-sum intervals are kept; strictly disjoint ones are rejected in
    // staging as Bounded::Diagonal (separate from distance pruning) and carried on Bounded.
    {
        const prs_test::Ring hex{{0, 0}, {2, 0}, {5, 2}, {4, 5}, {1, 5}, {-1, 2}};
        const prs::RayShooter R(hex);
        const choi::TypeF F(R);
        const choi::FDS touch{0, 2, 5, 1, choi::FDS::Fixed};     // y ranges [0, 2] and [2, 7] touch at 2
        const choi::FDS disjoint{0, 2, 3, 5, choi::FDS::Fixed};  // y ranges [0, 2] and [7, 10] are disjoint
        check(!F.diagonal_sums_disjoint(touch), "issue #52: touching diagonal-sum intervals were rejected");
        check(F.diagonal_sums_disjoint(disjoint), "issue #52: disjoint diagonal-sum intervals were not rejected");
        choi::TypeF::BoundCache cache;
        const choi::FieldValue pos_floor(1);
        choi::TypeF::Bounded bt{choi::Rational(0), touch, {}, choi::TypeF::Bounded::Kept, false};
        F.stage_bounds(bt, pos_floor, cache);
        check(!bt.diagonal_disjoint && bt.dropped != choi::TypeF::Bounded::Diagonal,
              "issue #52: touching F2 set was marked diagonally disjoint in staging");
        choi::TypeF::Bounded bd{choi::Rational(0), disjoint, {}, choi::TypeF::Bounded::Kept, false};
        F.stage_bounds(bd, pos_floor, cache);
        check(bd.diagonal_disjoint && bd.dropped == choi::TypeF::Bounded::Diagonal && bd.bound == 0,
              "issue #52: disjoint F2 set was not dropped as Bounded::Diagonal in staging");
    }
    // Issue #50: dedicated general-position fixture with chart-boundary (t = 0) and coincident
    // events (parallel horizontal/vertical and oblique vertex pairs plus a reflex notch).
    {
        const prs_test::Ring chart_coinc{{0, 0}, {10, 0}, {12, 2}, {12, 5}, {9, 6}, {5, 4}, {1, 6}, {-2, 4}, {-2, 1}};
        const prs::RayShooter R(chart_coinc);
        check(!choi::collinear_triple(R.polygon()).has_value(), "chart-boundary/coincident fixture: not in general position");
        choi::TypeF F(R);
        F.set_cross_check(true);
        choi::TypeF::GenerationTrace trace_opt;
        F.set_generation_trace(&trace_opt);
        const auto got = F.run();
        arb_rejections += F.stats().arb_filter_rejections;
        arb_disagreements += F.stats().arb_filter_disagreements;
        check(F.stats().scan_disagreements == 0, "chart-boundary/coincident fixture: feasibility scan disagreements");
        check(F.stats().arb_filter_disagreements == 0,
              "chart-boundary/coincident fixture: ArbFilterFT rejections disagreed with exact feasibility");
        const long boundary_before = trace_chart_boundary_events;
        const long coincident_before = trace_coincident_events;
        compare_with_reference(R, "chart-boundary/coincident fixture", F, got, std::move(trace_opt));
        check(trace_chart_boundary_events > boundary_before,
              "issue #50: chart-boundary fixture produced no t = 0 events");
        check(trace_coincident_events > coincident_before,
              "issue #50: coincident fixture produced no coincident events");
    }
    // Issue #101: exercise strictly-convex binary-search ray shooting (against RayShooter in
    // the reference generator) and 4-thread parallel TypeF::run() on strictly convex polygons.
    {
        const std::vector<std::pair<std::string, prs_test::Ring>> convex_cases{
            {"review 4 octagon (convex)", octagon},
            {"convex(8, 501)", prs_test::convex(8, 501)},
            {"convex(10, 502)", prs_test::convex(10, 502)},
            {"convex(12, 503)", prs_test::convex(12, 503)},
        };
        for (const auto& [cname, cring] : convex_cases) {
            const prs::RayShooter R(cring);
            check(R.polygon().strictly_convex(), cname + ": expected strictly convex polygon");
            choi::TypeF F(R);
            F.set_cross_check(true);
            choi::TypeF::GenerationTrace trace_opt;
            F.set_generation_trace(&trace_opt);
            const auto got = F.run();
            arb_rejections += F.stats().arb_filter_rejections;
            arb_disagreements += F.stats().arb_filter_disagreements;
            check(F.stats().scan_disagreements == 0, cname + ": feasibility scan disagreements");
            check(F.stats().arb_filter_disagreements == 0,
                  cname + ": ArbFilterFT rejections disagreed with exact feasibility");
            compare_with_reference(R, cname, F, got, std::move(trace_opt));
        }
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "polygons " << polygons << ": brute force " << ds << " DSs (" << feasible_ds << " feasible somewhere), "
              << mcs << " maximal configurations, " << bcs << " BCs at interval ends; run(): case (1) events " << events1
              << ", case (2) candidates " << cand2 << " (events " << events2 << "), " << found_ds << " DSs, " << shots
              << " ray shots; " << secs << " s\n";
    std::cout << "feasibility in run(): " << fchecks << " checks, " << fshots << " shots, " << ffaces
              << " triangles crossed (" << (fshots ? double(ffaces) / double(fshots) : 0.0) << " per shot, at most " << fmax
              << "); cross-checked against the scan at " << all_checks << " checks, " << disagreements
              << " disagreements; Arb filter cross-checked at " << arb_rejections << " rejections, " << arb_disagreements
              << " disagreements\n";
    std::cout << "F2 DSs skipped by their diagonal sums (issue #52): " << diagonal_skips << " in evaluate(), "
              << staged_diagonal << " in staging\n";
    std::cout << "staged bounds (issue #49): " << staged_pruned << " of " << staged_total
              << " DSs dropped before the sort with the floor at the best area\n";
    std::cout << "generation (issue #50): " << shots_opt_compared << " vertex and foot ray shots, against " << shots_reference
              << " for the reference generator (" << trace_chart_boundary_events << " chart-boundary, "
              << trace_coincident_events << " coincident events compared)\n";
    std::cout << "test_type_f: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
