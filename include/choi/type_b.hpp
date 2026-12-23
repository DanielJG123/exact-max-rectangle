// Locally maximal rectangles of type B1 (Section 4.4) with a reflex vertex u as the top side
// contact, found while the double staircase of u rotates over its interval I.
//
// A determining set Z = {u, p, q, v}: side contacts u on the top, p on the left, q on the
// bottom and v on the right. Gamma_theta(Z) is [p_x, v_x] x [q_y, u_y]. It lies in P exactly
// when both halves split by u's vertical line do:
// - the left half (diagonal u to (p_x, q_y)) when (p, q) is a step of S_theta(u) of type (A),
//   its hinge being the bottom-left corner;
// - the right half (diagonal u to (v_x, q_y)) when v = f(q), the upper end of the step of
//   S_{theta+pi/2}(u) at q's height, and (v_x, q_y) is not cut off by that step's oblique
//   segment. The paper does not state the last condition (spec/03 3.9): it changes when the
//   bottom-right corner reaches the oblique edge, one of B1's breaking configurations
//   (Fig. 2), at an orientation no event of the double staircase marks.
// p, q and v are reflex vertices (tips). For each maximal closed interval J of orientations
// on which Gamma_theta(Z) is feasible, the local maxima of the area are reported: critical
// points inside J, and the ends of J where the area does not increase into J (an end where
// it does is not a local maximum).
//
// Two ways to run, with the same output (tests/test_type_b1.cpp checks it):
// - incremental (default): each tip q of S_theta(u) has at most one candidate (its step
//   (p, q) and v = f(q)), with an open interval. A candidate is re-evaluated only when
//   something can change it: a change of S_theta(u) at q's step, a double staircase
//   alignment involving q, a change of S_{theta+pi/2}(u) in q's height range (found by a
//   height query on that staircase's lower-left neighbour, the tree of S_theta(u)), or its
//   own corner cut, kept in a small queue. O(log n) per event plus O(1) per candidate
//   change (spec/03 3.9);
// - recompute: the candidates are found afresh between every two consecutive events,
//   O(n log n) per event. It is the check for the incremental way.
#pragma once

#include "choi/families.hpp"

#include <array>
#include <map>
#include <optional>
#include <set>
#include <tuple>

namespace choi {

struct LocalMaxB {
    int u = -1, left = -1, bottom = -1, right = -1;
    Angle th;        // orientation (quadrant not reduced)
    RealRoot area;   // exact area
    bool endpoint = false;
    std::array<FieldValue, 4> box{};  // left, bottom, right, top in the axes at th
};

class TypeB1 {
   public:
    TypeB1(const EventMap& M, int u, bool recompute = false, SweepStats* stats = nullptr)
        : M_(M), P_(M.polygon()), u_(u), stats_(stats) {
        if (!recompute) {
            incremental();
            return;
        }
        DoubleStaircase ds(M, u);
        std::map<std::tuple<int, int, int>, b_detail::Intervals> feasible;
        Angle th = ds.start();
        for (;;) {
            const auto nx = ds.peek();
            const Angle until = nx ? *nx : ds.end();
            if (th < until) window(ds, th, until, feasible);
            if (!nx) break;
            th = until;
            while (ds.peek() && *ds.peek() == until) ds.process_next();
        }
        for (const auto& [key, iv] : feasible)
            for (const auto& [a, b] : iv.unioned())
                if (a < b) maxima_on(std::get<0>(key), std::get<1>(key), std::get<2>(key), a, b);
        if (stats_) stats_->record_rotation(ds);
    }
    // Shared rotation (spec/03 3.24): B1 runs on FamilyEngine::run_shared's rotation of u's
    // double staircase, through listener(); maxima() is filled once that run has finished.
    // The maxima equal those of TypeB1(M, u), in the same order (test_shared_families).
    TypeB1(const EventMap& M, int u, DeferredFamilies) : M_(M), P_(M.polygon()), u_(u), stats_(nullptr) {}
    RotationListener listener() {
        return {[this](DoubleStaircase& ds) { start(ds); }, [this] { return next_cut(); },
                [this](const Angle& th) { cut(th); }, [this](DoubleStaircase& ds, const Angle& th) { structural(ds, th); },
                [this](DoubleStaircase& ds) { finish(ds); }};
    }
    const std::vector<LocalMaxB>& maxima() const { return out_; }
    // Windows of a candidate split by the bottom-right corner reaching an oblique edge.
    long corner_cuts() const { return corner_cuts_; }

    // Candidates re-evaluated by the incremental way (all causes together).
    long reevaluations() const { return reevaluations_; }

   private:
    // ---- incremental ----
    struct Cand {
        bool valid = false;
        int p = -1, v = -1, o = -1;  // left and right contacts; oblique edge of f(q)'s step
        bool feasible = false;
        Angle since;                 // start of the current feasible interval
        std::optional<Angle> cut;    // the queued corner cut
    };
    using CutQueue = std::set<std::pair<Angle, int>>;

    // The candidate of tip q, read from the staircases at orientation s (between events).
    Cand candidate(const DoubleStaircase& ds, int q, const Angle& s) const {
        Cand c;
        if (q < 0 || !P_.is_reflex(q)) return c;
        const auto st = ds.low().step_ending_at(q);
        if (!st || st->oblique >= 0 || st->a < 0 || !P_.is_reflex(st->a)) return c;
        const FieldValue qy = local_at(P_.vertex(q), s).y;
        const Angle s2 = DoubleStaircase::to_right(s);
        const auto rs = ds.right().step_at_x(qy, &s2);
        if (!rs || rs->b < 0 || !P_.is_reflex(rs->b)) return c;
        c.valid = true;
        c.p = st->a;
        c.v = rs->b;
        c.o = rs->oblique;
        return c;
    }
    // "(v_x, q_y) on the line of o" in chart c, as cross(E2 - E1, C - E1).
    Poly cut_poly(int q, const Cand& c, int chart) const {
        const int k = ((chart % 4) + 4) % 4;
        const LocalLin V = local_lin(P_.vertex(c.v), k), Q = local_lin(P_.vertex(q), k);
        const LocalLin E1 = local_lin(P_.vertex(c.o), k), E2 = local_lin(P_.vertex(P_.next(c.o)), k);
        return corner_on_line(frac(V.X), frac(Q.Y), E1, E2);
    }
    bool feasible_after(int q, const Cand& c, const Angle& th) const {
        SweepTimer timer(stats_ ? &stats_->sign_seconds : nullptr);
        return c.o < 0 || sign_after(cut_poly(q, c, th.q), th.t) >= 0;
    }
    // The first corner cut of candidate c strictly after th and before the end of I.
    std::optional<Angle> next_cut(int q, const Cand& c, const Angle& th, const Angle& end) const {
        if (c.o < 0) return std::nullopt;
        for (int k = th.q; k <= end.q; ++k) {
            const Poly g = cut_poly(q, c, k);
            if (g.size() < 2) continue;
            for (const auto& r : isolate_condition_roots(g, stats_)) {
                const Angle a(k, r);
                if (r < RealRoot(Rational(0)) || !(a > th)) continue;
                if (a < end) return a;
                return std::nullopt;
            }
        }
        return std::nullopt;
    }
    void unschedule(Cand& c, int q, CutQueue& cuts) {
        if (c.cut) cuts.erase({*c.cut, q});
        c.cut.reset();
    }
    void schedule(Cand& c, int q, const Angle& th, const Angle& end, CutQueue& cuts) {
        unschedule(c, q, cuts);
        c.cut = next_cut(q, c, th, end);
        if (c.cut) cuts.insert({*c.cut, q});
    }
    void close(int q, const Cand& c, const Angle& a, const Angle& b) {
        if (a < b) maxima_on(c.p, q, c.v, a, b);
    }
    // Feasibility of an unchanged candidate may change (corner cut, or a new oblique edge).
    void refeasible(int q, Cand& c, const Angle& th) {
        const bool f = feasible_after(q, c, th);
        if (c.feasible && !f) close(q, c, c.since, th);
        if (!c.feasible && f) c.since = th;
        c.feasible = f;
    }
    // The candidate of q from now on is `fresh` (just after th).
    void transition(int q, Cand fresh, const Angle& th, const Angle& end, std::map<int, Cand>& cand, CutQueue& cuts) {
        ++reevaluations_;
        if (stats_) {
            ++stats_->evaluations;
            stats_->generated += fresh.valid;
        }
        Cand& c = cand[q];
        if (c.valid && fresh.valid && c.p == fresh.p && c.v == fresh.v) {
            if (c.o != fresh.o) {
                c.o = fresh.o;
                refeasible(q, c, th);
                schedule(c, q, th, end, cuts);
            }
            return;
        }
        if (c.valid && c.feasible) close(q, c, c.since, th);
        unschedule(c, q, cuts);
        c = fresh;
        if (!c.valid) return;
        c.feasible = feasible_after(q, c, th);
        c.since = th;
        schedule(c, q, th, end, cuts);
    }

    // The rotation of u's double staircase, driven by B1 itself: corner cuts strictly before
    // the next structural event first, then the events at one orientation together. The same
    // hooks run on a shared rotation (listener()).
    void incremental() {
        DoubleStaircase ds(M_, u_);
        ds.clear_changes();
        start(ds);
        for (;;) {
            const auto nd = ds.peek();
            const auto c = next_cut();
            if (c && (!nd || *c < *nd)) {
                cut(*c);
                continue;
            }
            if (!nd) break;
            const Angle th = *nd;
            while (ds.peek() && *ds.peek() == th) ds.process_next();
            structural(ds, th);
            ds.clear_changes();
        }
        finish(ds);
    }
    // The sweep's state, between the hooks.
    std::map<int, Cand> cand_;
    CutQueue cuts_;
    Angle end_;
    static Angle sample_after(const DoubleStaircase& ds, const Angle& th, const Angle& end) {
        const auto nx = ds.peek();
        return angle_between(th, nx ? *nx : end);
    }
    void start(DoubleStaircase& ds) {
        end_ = ds.end();
        const Angle s = sample_after(ds, ds.start(), end_);  // the candidates just after the start
        for (const Step& st : ds.low().steps())
            if (st.b >= 0) transition(st.b, candidate(ds, st.b, s), ds.start(), end_, cand_, cuts_);
    }
    std::optional<Angle> next_cut() const {
        if (cuts_.empty()) return std::nullopt;
        return cuts_.begin()->first;
    }
    void cut(const Angle& th) {
        while (!cuts_.empty() && cuts_.begin()->first == th) {
            const int q = cuts_.begin()->second;
            cuts_.erase(cuts_.begin());
            Cand& c = cand_[q];
            c.cut.reset();
            if (stats_) {
                ++stats_->updates[ConditionCut];
                ++stats_->evaluations;
            }
            refeasible(q, c, th);
            schedule(c, q, th, end_, cuts_);
        }
    }
    // After every event at th has been processed (the change logs are cleared by the caller).
    void structural(DoubleStaircase& ds, const Angle& th) {
        const Angle& end = end_;
        auto& cand = cand_;
        auto& cuts = cuts_;
        {
            const bool step_changes = ds.has_step_changes();
            if (!step_changes && !ds.has_cross_alignment()) return;
            const Angle s = sample_after(ds, th, end);
            std::set<int> affected;
            std::array<std::set<int>, ConditionCut> sources;
            auto mark = [&](int q, UpdateSource source) {
                affected.insert(q);
                if (stats_) sources[source].insert(q);
            };
            // Changes of S_theta(u): the lower ends of the steps removed and added.
            for (const auto* log : {&ds.low().removed_steps(), &ds.low().added_steps()})
                for (const Step& st : *log)
                    if (st.b >= 0) mark(st.b, LowStep);
            // Changes of S_{theta+pi/2}(u): the tips of S_theta(u) in the height range the changed
            // steps span. That staircase's x is C_theta's y; its left foot is delta-bar(u), its
            // lowest point (shared with S_theta(u)), and its down foot is the foot of u's
            // rightward ray, at u's height, its highest.
            {
                std::optional<FieldValue> lo, hi;
                bool to_bottom = false, to_top = false;
                for (const auto* log : {&ds.right().removed_steps(), &ds.right().added_steps()})
                    for (const Step& st : *log)
                        for (int w : {st.a, st.b}) {
                            if (w == MaintainedStaircase::L) { to_bottom = true; continue; }
                            if (w == MaintainedStaircase::D) { to_top = true; continue; }
                            const FieldValue y = local_at(P_.vertex(w), s).y;
                            if (!lo || y < *lo) lo = y;
                            if (!hi || y > *hi) hi = y;
                        }
                if (lo || to_bottom || to_top) {
                    const FieldValue ulo = local_at(P_.vertex(u_), s).y;
                    const FieldValue a = to_bottom ? ds.low().position_at(MaintainedStaircase::D, s).y : (lo ? *lo : ulo);
                    const FieldValue b = to_top || !hi ? ulo : *hi;
                    for (const Step& st : ds.low().steps_with_lower_end_in(a, b, &s))
                        if (st.b >= 0) mark(st.b, RightStep);
                }
            }
            // Double staircase alignments: f(q) may change for either vertex.
            // When changes coincide, the step logs also cover contacts that just left.
            for (const auto& [a, b] : ds.popped_pairs()) {
                if (!step_changes && !ds.is_cross_alignment(a, b)) continue;
                for (int w : {a, b})
                    if (P_.is_reflex(w) && ds.low().is_extremal(w)) mark(w, PoppedPair);
            }
            if (stats_)
                for (size_t i = 0; i < sources.size(); ++i) stats_->updates[i] += sources[i].size();
            for (int q : affected) transition(q, candidate(ds, q, s), th, end, cand, cuts);
        }
    }
    void finish(DoubleStaircase& ds) {
        for (auto& [q, c] : cand_)
            if (c.valid && c.feasible) close(q, c, c.since, end_);
        if (stats_) stats_->record_rotation(ds);
    }

    // ---- recompute ----
    // The candidates on the window (a, b) between two consecutive events, and the closed
    // sub-intervals of [a, b] on which each is feasible.
    void window(const DoubleStaircase& ds, const Angle& a, const Angle& b,
                std::map<std::tuple<int, int, int>, b_detail::Intervals>& feasible) {
        const Angle s = angle_between(a, b);
        const Angle s2 = DoubleStaircase::to_right(s);
        for (const Step& st : ds.low().steps()) {
            const int p = st.a, q = st.b;
            if (st.oblique >= 0 || p < 0 || q < 0 || !P_.is_reflex(p) || !P_.is_reflex(q)) continue;
            const auto rs = ds.right().step_at_x(local_at(P_.vertex(q), s).y, &s2);
            if (!rs || rs->b < 0 || !P_.is_reflex(rs->b)) continue;
            const int v = rs->b, o = rs->oblique;
            if (stats_) ++stats_->generated;
            auto& iv = feasible[{p, q, v}];
            if (o < 0) {
                if (stats_) ++stats_->evaluations;
                iv.add(a, b);
                continue;
            }
            // Chart by chart: the corner (v_x, q_y) must be on P's side of the line of o
            // (cross(E2 - E1, C - E1) >= 0).
            for (int qq = a.q; qq <= b.q; ++qq) {
                const bool first = qq == a.q, last = qq == b.q;
                const RealRoot lo = first ? a.t : RealRoot(Rational(0));
                if (last && !(lo < b.t)) continue;
                const int c = ((qq % 4) + 4) % 4;
                const LocalLin V = local_lin(P_.vertex(v), c), Q = local_lin(P_.vertex(q), c);
                const LocalLin E1 = local_lin(P_.vertex(o), c), E2 = local_lin(P_.vertex(P_.next(o)), c);
                const Poly cross = corner_on_line(frac(V.X), frac(Q.Y), E1, E2);
                std::vector<RealRoot> cuts{lo};
                if (cross.size() >= 2)
                    for (const auto& r : isolate_condition_roots(cross, stats_))
                        if (r > lo && (!last || r < b.t)) cuts.push_back(r);
                if (cuts.size() > 1) ++corner_cuts_;
                for (size_t i = 0; i < cuts.size(); ++i) {
                    const bool tail = i + 1 == cuts.size();
                    SweepTimer timer(stats_ ? &stats_->sign_seconds : nullptr);
                    if (stats_) ++stats_->evaluations;
                    const Rational x = tail ? (last ? rational_between(cuts[i], b.t) : b_detail::rational_above(cuts[i]))
                                            : rational_between(cuts[i], cuts[i + 1]);
                    if (sgn(b_detail::eval_poly(cross, x)) < 0) continue;
                    const Angle from(qq, cuts[i]);
                    const Angle to = tail ? (last ? b : Angle(qq + 1, Rational(0))) : Angle(qq, cuts[i + 1]);
                    iv.add(from, to);
                }
            }
        }
    }

    // Local maxima of the area of [p_x, v_x] x [q_y, u_y] over the closed interval [a, b].
    void maxima_on(int p, int q, int v, const Angle& a, const Angle& b) {
        SweepTimer timer(stats_ ? &stats_->maxima_seconds : nullptr);
        auto area = [&](int qq) {
            const int c = ((qq % 4) + 4) % 4;
            const LocalLin Pl = local_lin(P_.vertex(p), c), Ql = local_lin(P_.vertex(q), c);
            const LocalLin Vl = local_lin(P_.vertex(v), c), Ul = local_lin(P_.vertex(u_), c);
            return Frac{(Vl.X - Pl.X) * (Ul.Y - Ql.Y), Poly{Rational(1), Rational(0), Rational(1)}};
        };
        auto deriv = [&](const Frac& A) { return trim(derivative(A.N) * A.D - A.N * derivative(A.D)); };
        // Pruned mode (largest(), area_bounds.hpp): maxima below the floor are
        // dropped, and charts whose area is bounded below it are skipped.
        const RealRoot* floor = area_floor();
        auto push = [&](int qq, const RealRoot& t, bool endpoint) {
            const FieldValue a = value_at(area(qq), t);
            if (floor && a.below(*floor)) return;  // equal areas are kept (ties, issue #6)
            const int c = ((qq % 4) + 4) % 4;
            auto X = [&](int w) { return value_at(local_lin(P_.vertex(w), c).X, t); };
            auto Y = [&](int w) { return value_at(local_lin(P_.vertex(w), c).Y, t); };
            out_.push_back({u_, p, q, v, Angle(qq, t), a.to_root(), endpoint, {X(p), Y(q), X(v), Y(u_)}});
        };
        for (int qq = a.q; qq <= b.q; ++qq) {
            const Frac A = area(qq);
            const bool first = qq == a.q, last = qq == b.q;
            const RealRoot lo = first ? a.t : RealRoot(Rational(0));
            if (last && lo > b.t) continue;
            if (floor) {
                Rational lo_q = rational_below(lo);
                if (lo_q < 0) lo_q = 0;
                const auto ub = area_upper_bound(A.N, A.D, lo_q, last ? std::optional<Rational>(rational_above(b.t)) : std::nullopt);
                if (ub && *ub < lower_double(*floor)) continue;
            }
            const Poly g = deriv(A);
            // The joint with the previous chart, inside [a, b].
            if (!first && lo == RealRoot(Rational(0)) && b_detail::sign_before(g, lo) > 0 && sign_after(g, lo) < 0 &&
                (!last || lo < b.t))
                push(qq, lo, false);
            // Critical points strictly inside.
            // Only roots in (lo, b.t) are used: skip isolation if Descartes' rule proves there is
            // none in a closed rational interval around it (issue #150).
            Rational root_lo = lo.is_rational() ? lo.rational_value() : rational_below(lo);
            if (root_lo < 0) root_lo = 0;
            const std::optional<Rational> root_hi =
                last ? std::optional<Rational>(b.t.is_rational() ? b.t.rational_value() : rational_above(b.t))
                     : std::nullopt;
            if (g.size() >= 2 && !no_root_in(g, root_lo, root_hi))
                for (const auto& x : RealRoot::real_roots(g)) {
                    if (!(x > lo) || (last && !(x < b.t))) continue;
                    if (b_detail::sign_before(g, x) > 0 && sign_after(g, x) < 0) push(qq, x, false);
                }
            if (first && sign_after(g, a.t) <= 0) push(qq, a.t, true);
            if (last && b_detail::sign_before(g, b.t) >= 0) push(qq, b.t, true);
        }
    }

    const EventMap& M_;
    const prs::SimplePolygon& P_;
    int u_;
    SweepStats* stats_;
    std::vector<LocalMaxB> out_;
    long corner_cuts_ = 0;
    long reevaluations_ = 0;
};

// Locally maximal rectangles of type B2 (Section 4.5) with u as the top side contact, read
// from the double staircase of u. With q the bottom side contact, the left side is decided by
// S_theta(u) at q's height and the right side by S_{theta+pi/2}(u) (spec/03 3.10):
// - kind 0 (Fig. 5(b), q left of u): q is the lower end of a type (B) step of S_theta(u)
//   with oblique edge e, so the bottom-left corner eta-bar(q) is on e; v = f(q) is a tip.
//   Feasible unless the bottom-right corner (v_x, q_y) is cut by the oblique edge of f(q)'s
//   step (as for B1).
// - kind 1 (Fig. 5(b), q right of u): (q, v) is a type (A) step of S_{theta+pi/2}(u), so the
//   bottom-right corner is its hinge; e = g(q), the edge holding eta-bar(q). The rectangle
//   lies in P exactly when S_theta(u) at q's height is on the oblique segment of e, which the
//   paper checks by ray shooting ("we do not know if e appears on S_theta(u)"): the step of
//   S_theta(u) at q's height has oblique edge e and the corner is right of its upper end p'.
// - kind 2 (c = BL, cc top-right): (p, q) is a type (A) step of S_theta(u) with p and q tips,
//   and f(q) is the foot of u's rightward ray, on edge e ("the edge containing
//   lambda-bar(u)"). Feasible unless (lambda-bar_x, q_y) is cut by the oblique edge of
//   S_{theta+pi/2}(u)'s last step.
// The placements of the mirror family (spec/03 3.10) are found by the same procedure on the
// mirror image of P.
//
// Incremental by default, with a mode that recomputes between consecutive events.
struct LocalMaxB2 {
    int kind = -1;
    int u = -1, left = -1, bottom = -1, right = -1, edge = -1;
    Angle th;
    RealRoot area;
    bool endpoint = false;
    std::array<FieldValue, 4> box{};  // left, bottom, right, top in the axes at th
};

class TypeB2 {
   public:
    TypeB2(const EventMap& M, int u, bool recompute = false, SweepStats* stats = nullptr) : P_(M.polygon()), u_(u) {
        const FamilyEngine engine(M, u, [this](const DoubleStaircase& ds, const Angle& s, std::vector<Family>& out) {
            generate(ds, s, out);
        }, [this](const DoubleStaircase& ds, const Angle& s, FamilyChanges& changes) {
            update(ds, s, changes);
        }, recompute, stats);
        for (const auto& m : engine.maxima()) {
            const auto& id = m.id;
            out_.push_back({id[0], u, id[1], id[2], id[3], id[4], m.th, m.area, m.endpoint, m.box});
        }
    }
    const std::vector<LocalMaxB2>& maxima() const { return out_; }
    // For a shared rotation (FamilyEngine::run_shared): no engine of its own.
    TypeB2(const prs::SimplePolygon& P, int u, DeferredFamilies) : P_(P), u_(u) {}
    FamilyEngine::Generator generator() {
        return [this](const DoubleStaircase& ds, const Angle& s, std::vector<Family>& out) { generate(ds, s, out); };
    }
    FamilyEngine::Updater updater() {
        return [this](const DoubleStaircase& ds, const Angle& s, FamilyChanges& changes) { update(ds, s, changes); };
    }

   private:
    struct Candidate {
        int kind, p, q, v, edge;
        int cut = -1;        // kinds 0 and 2: edge that may cut the right corner
        int upper = -1;      // kind 1: upper end of the low step at q's height
        int left_edge = -1;  // kind 1: edge holding the upper end when it is the left foot
    };

    Family family(const Candidate& k) const {
        const Charts H{P_};
        const int u = u_;
        Family f;
        // Preserve the original interval key, including the conditions for the placement.
        f.id = {k.kind, k.p, k.q, k.v, k.edge, k.cut, k.upper, k.left_edge};
        f.anchors = {vertex_anchor(k.kind == 1 ? StaircaseSide::Right : StaircaseSide::Low, k.q)};
        f.rect = [H, u, k](int c) {
            const Frac T = H.Y(u, c), B = H.Y(k.q, c);
            if (k.kind == 2) return std::array<Frac, 4>{H.X(k.p, c), B, H.x_on(k.edge, c, T), T};
            return std::array<Frac, 4>{H.x_on(k.edge, c, B), B, H.X(k.v, c), T};
        };
        f.conditions = [H, u, k, rect = f.rect](int c) {
            std::vector<Poly> g;
            if (k.cut >= 0) {
                const auto r = rect(c);
                g.push_back(H.side(k.cut, c, r[2], r[1]));
            }
            if (k.kind == 1) {
                const Frac upper = k.upper >= 0 ? H.X(k.upper, c) : H.x_on(k.left_edge, c, H.Y(u, c));
                g.push_back(Charts::ge(H.x_on(k.edge, c, H.Y(k.q, c)), upper));
            }
            return g;
        };
        return f;
    }

    bool reflex(int w) const { return w >= 0 && P_.is_reflex(w); }

    void from_low(const DoubleStaircase& ds, const Step& st, const Angle& s, std::vector<Family>& out) const {
        const int p = st.a, q = st.b;
        if (!reflex(q)) return;
        // An oblique edge ending at q would put q at the corner (type B3).
        const bool kind0 = st.oblique >= 0 && st.oblique != P_.prev(q);
        const bool kind2 = st.oblique < 0 && reflex(p);
        if (!kind0 && !kind2) return;
        const Angle s2 = DoubleStaircase::to_right(s);
        const auto rs = ds.right().step_at_x(local_at(P_.vertex(q), s).y, &s2);
        if (!rs) return;
        if (kind0 && reflex(rs->b))
            out.push_back(family({0, -1, q, rs->b, st.oblique, rs->oblique}));
        if (kind2 && rs->b == MaintainedStaircase::D)
            out.push_back(family({2, p, q, -1, ds.right().down_edge(), rs->oblique}));
    }

    void from_right(const DoubleStaircase& ds, const Step& rs, const Angle& s, std::vector<Family>& out) const {
        const int q = rs.a, v = rs.b;
        if (!reflex(q) || !reflex(v) || rs.oblique >= 0) return;
        const auto ls = ds.low().step_at_height(local_at(P_.vertex(q), s).y, &s);
        if (ls && ls->oblique >= 0)
            out.push_back(family({1, -1, q, v, ls->oblique, -1, ls->a, ls->a < 0 ? ds.low().left_edge() : -1}));
    }

    void generate(const DoubleStaircase& ds, const Angle& s, std::vector<Family>& out) const {
        for (const Step& st : ds.low().steps()) from_low(ds, st, s, out);
        for (const Step& st : ds.right().steps()) from_right(ds, st, s, out);
    }

    void update(const DoubleStaircase& ds, const Angle& s, FamilyChanges& changes) const {
        std::set<int> low, right;
        std::array<std::set<std::pair<StaircaseSide, int>>, ConditionCut> sources;
        auto mark = [&](StaircaseSide side, int q, UpdateSource source) {
            (side == StaircaseSide::Low ? low : right).insert(q);
            if (changes.stats) sources[source].emplace(side, q);
        };
        const Angle s2 = DoubleStaircase::to_right(s);
        auto heights = [&](const Step& st, StaircaseSide side) {
            auto height = [&](int w) {
                if (w >= 0) return local_at(P_.vertex(w), s).y;
                const bool bottom = side == StaircaseSide::Low ? w == Step::down_foot : w == Step::left_foot;
                return bottom ? ds.low().position_at(Step::down_foot, s).y : local_at(P_.vertex(u_), s).y;
            };
            const auto a = height(st.a), b = height(st.b);
            return a <= b ? std::make_pair(a, b) : std::make_pair(b, a);
        };
        // A change on either side can change the step holding the opposite contact's height.
        for (const auto* log : {&ds.low().removed_steps(), &ds.low().added_steps()})
            for (const Step& step : *log) {
                if (reflex(step.b)) mark(StaircaseSide::Low, step.b, LowStep);
                const auto [lo, hi] = heights(step, StaircaseSide::Low);
                for (const Step& rs : ds.right().steps_with_start_in_x(lo, hi, &s2))
                    if (reflex(rs.a)) mark(StaircaseSide::Right, rs.a, LowStep);
            }
        for (const auto* log : {&ds.right().removed_steps(), &ds.right().added_steps()})
            for (const Step& step : *log) {
                if (reflex(step.a)) mark(StaircaseSide::Right, step.a, RightStep);
                const auto [lo, hi] = heights(step, StaircaseSide::Right);
                for (const Step& ls : ds.low().steps_with_lower_end_in(lo, hi, &s))
                    if (reflex(ls.b)) mark(StaircaseSide::Low, ls.b, RightStep);
            }
        const bool step_changes = ds.has_step_changes();
        for (const auto& [a, b] : ds.popped_pairs()) {
            if (!step_changes && !ds.is_cross_alignment(a, b)) continue;
            for (int w : {a, b}) {
                if (!reflex(w)) continue;
                if (ds.low().is_extremal(w)) mark(StaircaseSide::Low, w, PoppedPair);
                if (ds.right().is_extremal(w)) mark(StaircaseSide::Right, w, PoppedPair);
            }
        }
        if (changes.stats)
            for (size_t i = 0; i < sources.size(); ++i) changes.stats->updates[i] += sources[i].size();
        for (int q : low) {
            changes.invalidated.push_back(vertex_anchor(StaircaseSide::Low, q));
            if (auto st = ds.low().step_ending_at(q)) from_low(ds, *st, s, changes.families);
        }
        for (int q : right) {
            changes.invalidated.push_back(vertex_anchor(StaircaseSide::Right, q));
            if (auto st = ds.right().step_starting_at(q)) from_right(ds, *st, s, changes.families);
        }
    }

    const prs::SimplePolygon& P_;
    int u_;
    std::vector<LocalMaxB2> out_;
};

// Locally maximal rectangles of type B3 (Section 4.6) with u as the top side contact:
// Z = {u, e, v}, v the side contact on the right (a tip of S_{theta+pi/2}(u)) and the
// bottom-left corner c on edge e (e appears as an oblique segment of S_theta(u)). For a fixed
// theta the area over c on the line of e is a quadratic; its maximum on e is at the midpoint
// of pq (p, q: the line of e with the top line and with the right side) when that is on e,
// else at an endpoint of e. The three are taken as shapes: the midpoint, the first and the
// second endpoint of e.
//
// Feasibility is read from the double staircase (spec/03 3.11): the rectangle lies in P
// exactly when c lies on S_theta(u) (the midpoint on the oblique segment of e, between its
// step's upper end p' and lower end b'; an endpoint shape on a vertex that is extremal, the
// same rectangle whichever of the vertex's edges is e), and S_{theta+pi/2}(u) at c's
// height has v as the upper end of its step (a', v), with (v_x, c_y) not cut by that step's
// oblique edge. All are polynomial sign conditions. The paper finds the same
// rectangles per triple (u, e, v), with a binary search on C(u, v) and ray shooting; the
// mirror placement (c = TL) is found on the mirror image of P.
//
// TypeB3Sweep is the earlier sweep version: it reports every one-sided end of each shape's
// feasible interval, which the per-DS reference compares exactly. The solver used for the
// largest rectangle is TypeB3 (type_b3.hpp), the paper's per-pair procedure (spec/03 3.19).
// Incremental by default, with a mode that recomputes between consecutive events.
struct LocalMaxB3 {
    int u = -1, edge = -1, right = -1;
    int corner = -1;  // the vertex at the corner for an endpoint shape, -1 for the midpoint
    Angle th;
    RealRoot area;
    bool endpoint = false;
    std::array<FieldValue, 4> box{};  // left, bottom, right, top in the axes at th
};

class TypeB3Sweep {
   public:
    TypeB3Sweep(const EventMap& M, int u, bool recompute = false, SweepStats* stats = nullptr) : P_(M.polygon()), u_(u) {
        const FamilyEngine engine(M, u, [this](const DoubleStaircase& ds, const Angle&, std::vector<Family>& out) {
            generate(ds, out);
        }, [this](const DoubleStaircase& ds, const Angle&, FamilyChanges& changes) {
            update(ds, changes);
        }, recompute, stats);
        for (const auto& m : engine.maxima())
            out_.push_back({u, m.id[0], m.id[1], m.id[2], m.th, m.area, m.endpoint, m.box});
    }
    const std::vector<LocalMaxB3>& maxima() const { return out_; }

   private:
    void pair(const DoubleStaircase& ds, const Step& ls, int w, const Step& rs, std::vector<Family>& out) const {
        const int v = rs.b;
        if (v < 0 || !P_.is_reflex(v) || v == w) return;
        const Charts H{P_};
        const int u = u_, e = w >= 0 ? -1 : ls.oblique;
        const int le = ds.low().left_edge(), de = ds.low().down_edge(), rle = ds.right().left_edge();
        Family f;
        f.id = {e, v, w};
        f.anchors = {w >= 0 ? vertex_anchor(StaircaseSide::Low, w) : step_anchor(StaircaseSide::Low, ls),
                     step_anchor(StaircaseSide::Right, rs)};
        f.rect = [H, u, e, v, w](int c) {
            const Frac T = H.Y(u, c), R = H.X(v, c);
            if (w >= 0) return std::array<Frac, 4>{H.X(w, c), H.Y(w, c), R, T};
            return std::array<Frac, 4>{Charts::mid(H.x_on(e, c, T), R), Charts::mid(T, H.y_on(e, c, R)), R, T};
        };
        f.conditions = [H, u, e, v, ls, rs, le, de, rle, rect = f.rect](int c) {
            const auto [L, B, R, T] = rect(c);
            std::vector<Poly> g;
            if (e >= 0) {
                g.push_back(Charts::ge(L, ls.a >= 0 ? H.X(ls.a, c) : H.x_on(le, c, T)));
                g.push_back(Charts::ge(B, ls.b >= 0 ? H.Y(ls.b, c) : H.y_on(de, c, H.X(u, c))));
            }
            g.push_back(Charts::ge(B, rs.a >= 0 ? H.Y(rs.a, c) : H.y_on(rle, c, H.X(u, c))));
            g.push_back(Charts::ge(H.Y(v, c), B));
            if (rs.oblique >= 0) g.push_back(H.side(rs.oblique, c, R, B));
            return g;
        };
        out.push_back(std::move(f));
    }

    void generate(const DoubleStaircase& ds, std::vector<Family>& out) const {
        const auto rights = ds.right().steps();
        for (const Step& ls : ds.low().steps()) {
            // Each extremal vertex is the lower end of exactly one step.
            for (const Step& rs : rights) {
                if (ls.oblique >= 0) pair(ds, ls, -1, rs, out);
                if (ls.b >= 0) pair(ds, ls, ls.b, rs, out);
            }
        }
    }

    void update(const DoubleStaircase& ds, FamilyChanges& changes) const {
        const StaircaseChanges low(ds.low()), right(ds.right());
        std::vector<Step> changed_low_segments, new_vertices, changed_right;
        for (int a : low.step_starts) {
            changes.invalidated.push_back({StaircaseSide::Low, FamilyAnchor::Kind::Step, a});
            if (auto st = ds.low().step_starting_at(a); st && st->oblique >= 0) changed_low_segments.push_back(*st);
        }
        for (const auto& [w, change] : low.vertex_changes) {
            if (change == 0) continue;
            changes.invalidated.push_back(vertex_anchor(StaircaseSide::Low, w));
            if (change > 0) new_vertices.push_back(ds.low().step_ending_at(w).value());
        }
        for (int a : right.step_starts) {
            changes.invalidated.push_back({StaircaseSide::Right, FamilyAnchor::Kind::Step, a});
            if (auto st = ds.right().step_starting_at(a); st && st->b >= 0 && P_.is_reflex(st->b)) changed_right.push_back(*st);
        }
        // Height alignments are conditions of the pair itself. Only a changed step or vertex
        // needs new pairs, including the ones that were absent before this event.
        const size_t start = changes.families.size();
        if (!changed_low_segments.empty() || !new_vertices.empty()) {
            for (const Step& rs : ds.right().steps()) {
                if (changes.stats) {
                    ++changes.scanned_steps;
                    changes.pair_attempts += changed_low_segments.size() + new_vertices.size();
                }
                for (const Step& ls : changed_low_segments) pair(ds, ls, -1, rs, changes.families);
                for (const Step& ls : new_vertices) pair(ds, ls, ls.b, rs, changes.families);
            }
        }
        changes.count_generated(LowStep, start);
        const size_t after_low = changes.families.size();
        if (!changed_right.empty()) {
            for (const Step& ls : ds.low().steps()) {
                const bool midpoint = ls.oblique >= 0 && low.step_starts.count(ls.a) == 0;
                const bool vertex = ls.b >= 0 && !low.vertex_changed(ls.b);
                if (changes.stats) {
                    ++changes.scanned_steps;
                    changes.pair_attempts += (size_t(midpoint) + size_t(vertex)) * changed_right.size();
                }
                for (const Step& rs : changed_right) {
                    if (midpoint) pair(ds, ls, -1, rs, changes.families);
                    if (vertex) pair(ds, ls, ls.b, rs, changes.families);
                }
            }
        }
        changes.count_generated(RightStep, after_low);
    }

    const prs::SimplePolygon& P_;
    int u_;
    std::vector<LocalMaxB3> out_;
};

}  // namespace choi
