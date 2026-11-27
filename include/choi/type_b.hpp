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

#include "choi/double_staircase.hpp"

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
};

namespace b_detail {

inline Rational eval_poly(const Poly& p, const Rational& t) {
    Rational v = 0;
    for (auto it = p.rbegin(); it != p.rend(); ++it) v = v * t + *it;
    return v;
}
// Sign of p just before the root (or point) x, from a rational between x and the next
// smaller root of p. The chart's parametrisation extends to t < 0, so this also works at
// t = 0.
inline int sign_before(const Poly& p, const RealRoot& x) {
    if (p.empty()) return 0;
    std::optional<RealRoot> lo;
    if (p.size() >= 2)
        for (const auto& r : RealRoot::real_roots(p))
            if (r < x && (!lo || r > *lo)) lo = r;
    const RealRoot a = lo ? *lo : RealRoot(Rational(static_cast<long>(std::floor(x.approx())) - 1));
    return sgn(eval_poly(p, rational_between(a, x)));
}
// A rational strictly above x.
inline Rational rational_above(const RealRoot& x) {
    return rational_between(x, RealRoot(Rational(static_cast<long>(std::floor(x.approx())) + 2)));
}

// Closed intervals of orientations, merged when one ends where the next starts.
struct Intervals {
    std::vector<std::pair<Angle, Angle>> v;
    void add(const Angle& a, const Angle& b) {
        if (!v.empty() && v.back().second == a) v.back().second = b;
        else v.emplace_back(a, b);
    }
};

}  // namespace b_detail

class TypeB1 {
   public:
    TypeB1(const EventMap& M, int u, bool recompute = false) : M_(M), P_(M.polygon()), u_(u) {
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
            for (const auto& [a, b] : iv.v)
                if (a < b) maxima_on(std::get<0>(key), std::get<1>(key), std::get<2>(key), a, b);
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
        if (q < 0 || !P_.is_reflex(q) || !ds.low().is_extremal(q)) return c;
        const FieldValue qy = local_at(P_.vertex(q), s).y;
        std::optional<Step> st;
        for (const Step& x : ds.low().steps_with_lower_end_in(qy, qy, &s))
            if (x.b == q) st = x;
        if (!st || st->oblique >= 0 || st->a < 0 || !P_.is_reflex(st->a)) return c;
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
        return c.o < 0 || sign_after(cut_poly(q, c, th.q), th.t) >= 0;
    }
    // The first corner cut of candidate c strictly after th and before the end of I.
    std::optional<Angle> next_cut(int q, const Cand& c, const Angle& th, const Angle& end) const {
        if (c.o < 0) return std::nullopt;
        for (int k = th.q; k <= end.q; ++k) {
            const Poly g = cut_poly(q, c, k);
            if (g.size() < 2) continue;
            for (const auto& r : RealRoot::real_roots(g)) {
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

    void incremental() {
        DoubleStaircase ds(M_, u_);
        ds.clear_changes();
        const Angle end = ds.end();
        std::map<int, Cand> cand;
        CutQueue cuts;
        auto sample_after = [&](const Angle& th) {
            const auto nx = ds.peek();
            return angle_between(th, nx ? *nx : end);
        };
        {  // The candidates just after the start.
            const Angle s = sample_after(ds.start());
            for (const Step& st : ds.low().steps())
                if (st.b >= 0) transition(st.b, candidate(ds, st.b, s), ds.start(), end, cand, cuts);
        }
        for (;;) {
            const auto nd = ds.peek();
            const bool cut_first = !cuts.empty() && (!nd || cuts.begin()->first < *nd);
            if (cut_first) {
                const Angle th = cuts.begin()->first;
                while (!cuts.empty() && cuts.begin()->first == th) {
                    const int q = cuts.begin()->second;
                    cuts.erase(cuts.begin());
                    Cand& c = cand[q];
                    c.cut.reset();
                    refeasible(q, c, th);
                    schedule(c, q, th, end, cuts);
                }
                continue;
            }
            if (!nd) break;
            const Angle th = *nd;
            while (ds.peek() && *ds.peek() == th) ds.process_next();
            const Angle s = sample_after(th);
            std::set<int> affected;
            // Changes of S_theta(u): the lower ends of the steps removed and added.
            for (const auto* log : {&ds.low().removed_steps(), &ds.low().added_steps()})
                for (const Step& st : *log)
                    if (st.b >= 0) affected.insert(st.b);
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
                        if (st.b >= 0) affected.insert(st.b);
                }
            }
            // Double staircase alignments: f(q) may change for either vertex.
            for (const auto& [a, b] : ds.popped_pairs()) {
                affected.insert(a);
                affected.insert(b);
            }
            ds.clear_changes();
            for (int q : affected) transition(q, candidate(ds, q, s), th, end, cand, cuts);
        }
        for (auto& [q, c] : cand)
            if (c.valid && c.feasible) close(q, c, c.since, end);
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
            auto& iv = feasible[{p, q, v}];
            if (o < 0) {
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
                    for (const auto& r : RealRoot::real_roots(cross))
                        if (r > lo && (!last || r < b.t)) cuts.push_back(r);
                if (cuts.size() > 1) ++corner_cuts_;
                for (size_t i = 0; i < cuts.size(); ++i) {
                    const bool tail = i + 1 == cuts.size();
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
        auto area = [&](int qq) {
            const int c = ((qq % 4) + 4) % 4;
            const LocalLin Pl = local_lin(P_.vertex(p), c), Ql = local_lin(P_.vertex(q), c);
            const LocalLin Vl = local_lin(P_.vertex(v), c), Ul = local_lin(P_.vertex(u_), c);
            return Frac{(Vl.X - Pl.X) * (Ul.Y - Ql.Y), Poly{Rational(1), Rational(0), Rational(1)}};
        };
        auto deriv = [&](const Frac& A) { return trim(derivative(A.N) * A.D - A.N * derivative(A.D)); };
        auto push = [&](int qq, const RealRoot& t, bool endpoint) {
            out_.push_back({u_, p, q, v, Angle(qq, t), value_at(area(qq), t).to_root(), endpoint});
        };
        for (int qq = a.q; qq <= b.q; ++qq) {
            const Frac A = area(qq);
            const Poly g = deriv(A);
            const bool first = qq == a.q, last = qq == b.q;
            const RealRoot lo = first ? a.t : RealRoot(Rational(0));
            if (last && lo > b.t) continue;
            // The joint with the previous chart, inside [a, b].
            if (!first && lo == RealRoot(Rational(0)) && b_detail::sign_before(g, lo) > 0 && sign_after(g, lo) < 0 &&
                (!last || lo < b.t))
                push(qq, lo, false);
            // Critical points strictly inside.
            if (g.size() >= 2)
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
    std::vector<LocalMaxB> out_;
    long corner_cuts_ = 0;
    long reevaluations_ = 0;
};

}  // namespace choi
