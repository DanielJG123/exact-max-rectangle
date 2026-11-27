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
// This version recomputes the candidates between every two consecutive events.
struct LocalMaxB2 {
    int kind = -1;
    int u = -1, left = -1, bottom = -1, right = -1, edge = -1;
    Angle th;
    RealRoot area;
    bool endpoint = false;
};

namespace b_detail {
inline Frac frac_sub(const Frac& a, const Frac& b) { return {a.N * b.D - b.N * a.D, a.D * b.D}; }
// x on the line of edge e (chart c) at height Y.
inline Frac x_on_edge_at(const prs::SimplePolygon& P, int e, int c, const Frac& Y) {
    const LocalLin E1 = local_lin(P.vertex(e), c), E2 = local_lin(P.vertex(P.next(e)), c);
    const Poly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
    return {E1.X * dY * Y.D + (Y.N - E1.Y * Y.D) * dX, dY * Y.D};
}
// The point (X, Y) is on P's side of the line of edge e (cross >= 0), as a polynomial whose
// sign is that of the cross product.
inline Poly side_poly(const prs::SimplePolygon& P, int e, int c, const Frac& X, const Frac& Y) {
    const LocalLin E1 = local_lin(P.vertex(e), c), E2 = local_lin(P.vertex(P.next(e)), c);
    return corner_on_line(X, Y, E1, E2) * X.D * Y.D;
}
}  // namespace b_detail

class TypeB2 {
   public:
    TypeB2(const EventMap& M, int u) : P_(M.polygon()), u_(u) {
        DoubleStaircase ds(M, u);
        std::map<Key, b_detail::Intervals> feasible;
        std::map<Key, Cand> cands;
        Angle th = ds.start();
        for (;;) {
            const auto nx = ds.peek();
            const Angle until = nx ? *nx : ds.end();
            if (th < until) window(ds, th, until, feasible, cands);
            if (!nx) break;
            th = until;
            while (ds.peek() && *ds.peek() == until) ds.process_next();
        }
        for (const auto& [key, iv] : feasible)
            for (const auto& [a, b] : iv.v)
                if (a < b) maxima_on(cands.at(key), a, b);
    }
    const std::vector<LocalMaxB2>& maxima() const { return out_; }

   private:
    // A candidate. Its rectangle and conditions depend only on these fields and the chart.
    struct Cand {
        int kind = -1, p = -1, q = -1, v = -1, e = -1;
        int cut_edge = -1;   // kinds 0, 2: the oblique edge that may cut the right corner
        int left_end = -1;   // kind 1: upper end p' of the step of S_theta(u) at q's height
        int left_edge = -1;  // kind 1 with p' the left foot: the edge holding it
    };
    using Key = std::tuple<int, int, int, int, int, int, int, int>;
    static Key key(const Cand& c) { return {c.kind, c.p, c.q, c.v, c.e, c.cut_edge, c.left_end, c.left_edge}; }

    Frac X(int w, int c) const { return frac(local_lin(P_.vertex(w), c).X); }
    Frac Y(int w, int c) const { return frac(local_lin(P_.vertex(w), c).Y); }
    // Left, bottom, right, top of the rectangle in chart c.
    std::array<Frac, 4> rect(const Cand& k, int c) const {
        const Frac T = Y(u_, c), B = Y(k.q, c);
        if (k.kind == 2) return {X(k.p, c), B, b_detail::x_on_edge_at(P_, k.e, c, T), T};
        return {b_detail::x_on_edge_at(P_, k.e, c, B), B, X(k.v, c), T};
    }
    // Polynomials that must be >= 0 for the rectangle to be feasible (within a window).
    std::vector<Poly> conditions(const Cand& k, int c) const {
        const auto r = rect(k, c);
        std::vector<Poly> out;
        if (k.cut_edge >= 0) out.push_back(b_detail::side_poly(P_, k.cut_edge, c, r[2], r[1]));
        if (k.kind == 1) {
            // The corner is right of the upper end p' of the step (or of the left foot).
            const Frac px = k.left_end >= 0 ? X(k.left_end, c) : b_detail::x_on_edge_at(P_, k.left_edge, c, Y(u_, c));
            const Frac d = b_detail::frac_sub(r[0], px);
            out.push_back(d.N * d.D);
        }
        return out;
    }
    Frac area(const Cand& k, int c) const {
        const auto r = rect(k, c);
        const Frac w = b_detail::frac_sub(r[2], r[0]), h = b_detail::frac_sub(r[3], r[1]);
        return {w.N * h.N, w.D * h.D * Poly{Rational(1), Rational(0), Rational(1)}};
    }

    void window(const DoubleStaircase& ds, const Angle& a, const Angle& b, std::map<Key, b_detail::Intervals>& feasible,
                std::map<Key, Cand>& cands) const {
        const Angle s = angle_between(a, b);
        const Angle s2 = DoubleStaircase::to_right(s);
        std::vector<Cand> found;
        auto reflex = [&](int w) { return w >= 0 && P_.is_reflex(w); };
        for (const Step& st : ds.low().steps()) {
            const int p = st.a, q = st.b;
            if (!reflex(q)) continue;
            const auto rs = ds.right().step_at_x(local_at(P_.vertex(q), s).y, &s2);
            if (!rs) continue;
            // The oblique edge must not end at q: then the corner eta-bar(q) is q itself, a corner
            // contact on a vertex with u and v (type B3), not a side contact on the bottom.
            if (st.oblique >= 0 && st.oblique != P_.prev(q) && reflex(rs->b))
                found.push_back({0, -1, q, rs->b, st.oblique, rs->oblique, -1, -1});
            if (st.oblique < 0 && reflex(p) && rs->b == MaintainedStaircase::D)
                found.push_back({2, p, q, -1, ds.right().down_edge(), rs->oblique, -1, -1});
        }
        for (const Step& rs : ds.right().steps()) {
            const int q = rs.a, v = rs.b;
            if (!reflex(q) || !reflex(v) || rs.oblique >= 0) continue;
            const auto ls = ds.low().step_at_height(local_at(P_.vertex(q), s).y, &s);
            if (!ls || ls->oblique < 0) continue;
            found.push_back({1, -1, q, v, ls->oblique, -1, ls->a, ls->a < 0 ? ds.low().left_edge() : -1});
        }
        for (const Cand& k : found) {
            cands[key(k)] = k;
            auto& iv = feasible[key(k)];
            for (int qq = a.q; qq <= b.q; ++qq) {
                const bool first = qq == a.q, last = qq == b.q;
                const RealRoot lo = first ? a.t : RealRoot(Rational(0));
                if (last && !(lo < b.t)) continue;
                const auto conds = conditions(k, qq);
                std::vector<RealRoot> cuts{lo};
                for (const Poly& g0 : conds) {
                    const Poly g = trim(g0);
                    if (g.size() >= 2)
                        for (const auto& r : RealRoot::real_roots(g))
                            if (r > lo && (!last || r < b.t)) cuts.push_back(r);
                }
                std::sort(cuts.begin(), cuts.end());
                cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
                for (size_t i = 0; i < cuts.size(); ++i) {
                    const bool tail = i + 1 == cuts.size();
                    const Rational x = tail ? (last ? rational_between(cuts[i], b.t) : b_detail::rational_above(cuts[i]))
                                            : rational_between(cuts[i], cuts[i + 1]);
                    bool ok = true;
                    for (const Poly& g : conds) ok = ok && sgn(b_detail::eval_poly(g, x)) >= 0;
                    if (!ok) continue;
                    iv.add(Angle(qq, cuts[i]), tail ? (last ? b : Angle(qq + 1, Rational(0))) : Angle(qq, cuts[i + 1]));
                }
            }
        }
    }

    void maxima_on(const Cand& k, const Angle& a, const Angle& b) {
        auto push = [&](int qq, const RealRoot& t, bool endpoint) {
            out_.push_back({k.kind, u_, k.p, k.q, k.v, k.e, Angle(qq, t), value_at(area(k, qq), t).to_root(), endpoint});
        };
        for (int qq = a.q; qq <= b.q; ++qq) {
            const Frac A = area(k, qq);
            const Poly g = trim(derivative(A.N) * A.D - A.N * derivative(A.D));
            const bool first = qq == a.q, last = qq == b.q;
            const RealRoot lo = first ? a.t : RealRoot(Rational(0));
            if (last && lo > b.t) continue;
            if (!first && b_detail::sign_before(g, lo) > 0 && sign_after(g, lo) < 0 && (!last || lo < b.t)) push(qq, lo, false);
            if (g.size() >= 2)
                for (const auto& x : RealRoot::real_roots(g)) {
                    if (!(x > lo) || (last && !(x < b.t))) continue;
                    if (b_detail::sign_before(g, x) > 0 && sign_after(g, x) < 0) push(qq, x, false);
                }
            if (first && sign_after(g, a.t) <= 0) push(qq, a.t, true);
            if (last && b_detail::sign_before(g, b.t) >= 0) push(qq, b.t, true);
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
// same rectangle whichever of the vertex's edges is e), and S_{theta+pi/2}(u) at c's height has v as the upper end of its step
// (a', v), with (v_x, c_y) not cut by that step's oblique edge. All are polynomial sign
// conditions, solved exactly in each window between events. The paper finds the same
// rectangles per triple (u, e, v), with a binary search on C(u, v) and ray shooting; the
// mirror placement (c = TL) is found on the mirror image of P.
//
// This version recomputes the candidates between every two consecutive events.
struct LocalMaxB3 {
    int u = -1, edge = -1, right = -1;
    int corner = -1;  // the vertex at the corner for an endpoint shape, -1 for the midpoint
    Angle th;
    RealRoot area;
    bool endpoint = false;
};

class TypeB3 {
   public:
    TypeB3(const EventMap& M, int u) : P_(M.polygon()), u_(u) {
        DoubleStaircase ds(M, u);
        std::map<DsKey, b_detail::Intervals> feasible;
        std::map<DsKey, Cand> cands;
        Angle th = ds.start();
        for (;;) {
            const auto nx = ds.peek();
            const Angle until = nx ? *nx : ds.end();
            if (th < until) window(ds, th, until, feasible, cands);
            if (!nx) break;
            th = until;
            while (ds.peek() && *ds.peek() == until) ds.process_next();
        }
        for (const auto& [key, iv] : feasible)
            for (const auto& [a, b] : iv.v)
                if (a < b) maxima_on(cands.at(key), a, b);
    }
    const std::vector<LocalMaxB3>& maxima() const { return out_; }

   private:
    struct Cand {
        int e = -1, v = -1, corner = -1;     // corner: -1 midpoint (on e), else a vertex (e = -1)
        int up = -1, up_edge = -1;           // upper end p' of e's step (or the left foot's edge)
        int low = -1, low_edge = -1;         // lower end b' of e's step (or the down foot's edge)
        int below = -1, below_edge = -1;     // lower end a' of v's step (or the foot delta-bar's edge)
        int cut = -1;                        // oblique edge of v's step
    };
    using Key = std::tuple<int, int, int, int, int, int, int, int, int, int>;
    // The determining set and shape: intervals are kept per DS, whatever steps surround it.
    using DsKey = std::tuple<int, int, int>;
    static DsKey ds_key(const Cand& c) { return {c.e, c.v, c.corner}; }
    static Key key(const Cand& c) {
        return {c.e, c.v, c.corner, c.up, c.up_edge, c.low, c.low_edge, c.below, c.below_edge, c.cut};
    }

    Frac X(int w, int c) const { return frac(local_lin(P_.vertex(w), c).X); }
    Frac Y(int w, int c) const { return frac(local_lin(P_.vertex(w), c).Y); }
    // y on the line of edge e at abscissa x.
    Frac y_on_edge_at(int e, int c, const Frac& x) const {
        const LocalLin E1 = local_lin(P_.vertex(e), c), E2 = local_lin(P_.vertex(P_.next(e)), c);
        const Poly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
        return {E1.Y * dX * x.D + (x.N - E1.X * x.D) * dY, dX * x.D};
    }
    // The corner c in chart ch.
    std::pair<Frac, Frac> corner(const Cand& k, int ch) const {
        if (k.corner >= 0) return {X(k.corner, ch), Y(k.corner, ch)};
        const Frac T = Y(u_, ch), R = X(k.v, ch);
        const Frac px = b_detail::x_on_edge_at(P_, k.e, ch, T), qy = y_on_edge_at(k.e, ch, R);
        auto half_sum = [](const Frac& a, const Frac& b) { return Frac{a.N * b.D + b.N * a.D, a.D * b.D * Poly{Rational(2)}}; };
        return {half_sum(px, R), half_sum(T, qy)};
    }
    std::vector<Poly> conditions(const Cand& k, int ch) const {
        const auto [cx, cy] = corner(k, ch);
        const Frac T = Y(u_, ch), R = X(k.v, ch), UX = X(u_, ch);
        auto ge = [](const Frac& a, const Frac& b) {  // a >= b
            const Frac d = b_detail::frac_sub(a, b);
            return d.N * d.D;
        };
        std::vector<Poly> out;
        // The midpoint on the oblique segment of e: right of its step's upper end, above its
        // lower end. (A corner on a vertex is on S_theta(u) because the vertex is extremal.)
        if (k.e >= 0) {
            out.push_back(ge(cx, k.up >= 0 ? X(k.up, ch) : b_detail::x_on_edge_at(P_, k.up_edge, ch, T)));
            out.push_back(ge(cy, k.low >= 0 ? Y(k.low, ch) : y_on_edge_at(k.low_edge, ch, UX)));
        }
        // v's step of S_{theta+pi/2}(u) holds c's height; v above c.
        out.push_back(ge(cy, k.below >= 0 ? Y(k.below, ch) : y_on_edge_at(k.below_edge, ch, UX)));
        out.push_back(ge(Y(k.v, ch), cy));
        if (k.cut >= 0) out.push_back(b_detail::side_poly(P_, k.cut, ch, R, cy));
        return out;
    }
    Frac area(const Cand& k, int ch) const {
        const auto [cx, cy] = corner(k, ch);
        const Frac w = b_detail::frac_sub(X(k.v, ch), cx), h = b_detail::frac_sub(Y(u_, ch), cy);
        return {w.N * h.N, w.D * h.D * Poly{Rational(1), Rational(0), Rational(1)}};
    }

    void window(const DoubleStaircase& ds, const Angle& a, const Angle& b, std::map<DsKey, b_detail::Intervals>& feasible,
                std::map<DsKey, Cand>& cands) const {
        std::vector<Cand> found;
        // Corners: the midpoint on each oblique segment of S_theta(u), and each extremal vertex
        // of S_theta(u) (the endpoint shapes: a corner on a vertex is the same rectangle
        // whichever of its edges is e).
        std::vector<std::pair<int, const Step*>> corners;  // (vertex or -1, the step for a midpoint)
        std::vector<int> vertices;
        const auto lows = ds.low().steps();
        for (const Step& ls : lows) {
            if (ls.oblique >= 0) corners.emplace_back(-1, &ls);
            for (int w : {ls.a, ls.b})
                if (w >= 0 && std::find(vertices.begin(), vertices.end(), w) == vertices.end()) vertices.push_back(w);
        }
        for (int w : vertices) corners.emplace_back(w, nullptr);
        for (const auto& [w, ls] : corners) {
            for (const Step& rs : ds.right().steps()) {
                if (rs.b < 0 || !P_.is_reflex(rs.b) || rs.b == w) continue;
                Cand k;
                k.v = rs.b;
                k.corner = w;
                if (ls) {
                    k.e = ls->oblique;
                    k.up = ls->a >= 0 ? ls->a : -1;
                    k.up_edge = ls->a < 0 ? ds.low().left_edge() : -1;
                    k.low = ls->b >= 0 ? ls->b : -1;
                    k.low_edge = ls->b < 0 ? ds.low().down_edge() : -1;
                }
                k.below = rs.a >= 0 ? rs.a : -1;
                k.below_edge = rs.a < 0 ? ds.right().left_edge() : -1;
                k.cut = rs.oblique;
                found.push_back(k);
            }
        }
        for (const Cand& k : found) {
            bool any = false;
            b_detail::Intervals iv;
            for (int qq = a.q; qq <= b.q; ++qq) {
                const bool first = qq == a.q, last = qq == b.q;
                const RealRoot lo = first ? a.t : RealRoot(Rational(0));
                if (last && !(lo < b.t)) continue;
                const auto conds = conditions(k, qq);
                std::vector<RealRoot> cuts{lo};
                for (const Poly& g0 : conds) {
                    const Poly g = trim(g0);
                    if (g.size() >= 2)
                        for (const auto& r : RealRoot::real_roots(g))
                            if (r > lo && (!last || r < b.t)) cuts.push_back(r);
                }
                std::sort(cuts.begin(), cuts.end());
                cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
                for (size_t i = 0; i < cuts.size(); ++i) {
                    const bool tail = i + 1 == cuts.size();
                    const Rational x = tail ? (last ? rational_between(cuts[i], b.t) : b_detail::rational_above(cuts[i]))
                                            : rational_between(cuts[i], cuts[i + 1]);
                    bool ok = true;
                    for (const Poly& g : conds) ok = ok && sgn(b_detail::eval_poly(g, x)) >= 0;
                    if (!ok) continue;
                    iv.add(Angle(qq, cuts[i]), tail ? (last ? b : Angle(qq + 1, Rational(0))) : Angle(qq, cuts[i + 1]));
                    any = true;
                }
            }
            if (!any) continue;
            cands[ds_key(k)] = k;
            for (const auto& [x, y] : iv.v) feasible[ds_key(k)].add(x, y);
        }
    }

    void maxima_on(const Cand& k, const Angle& a, const Angle& b) {
        auto push = [&](int qq, const RealRoot& t, bool endpoint) {
            out_.push_back({u_, k.e, k.v, k.corner, Angle(qq, t), value_at(area(k, qq), t).to_root(), endpoint});
        };
        for (int qq = a.q; qq <= b.q; ++qq) {
            const Frac A = area(k, qq);
            const Poly g = trim(derivative(A.N) * A.D - A.N * derivative(A.D));
            const bool first = qq == a.q, last = qq == b.q;
            const RealRoot lo = first ? a.t : RealRoot(Rational(0));
            if (last && lo > b.t) continue;
            if (!first && b_detail::sign_before(g, lo) > 0 && sign_after(g, lo) < 0 && (!last || lo < b.t)) push(qq, lo, false);
            if (g.size() >= 2)
                for (const auto& x : RealRoot::real_roots(g)) {
                    if (!(x > lo) || (last && !(x < b.t))) continue;
                    if (b_detail::sign_before(g, x) > 0 && sign_after(g, x) < 0) push(qq, x, false);
                }
            if (first && sign_after(g, a.t) <= 0) push(qq, a.t, true);
            if (last && b_detail::sign_before(g, b.t) >= 0) push(qq, b.t, true);
        }
    }

    const prs::SimplePolygon& P_;
    int u_;
    std::vector<LocalMaxB3> out_;
};

}  // namespace choi
