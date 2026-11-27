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
// This version recomputes the candidates between every two consecutive events of the
// double staircase, so it costs O(n log n) per event: it is the reference against which the
// paper's O(1)-per-event detection is checked.
#pragma once

#include "choi/double_staircase.hpp"

#include <map>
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
    TypeB1(const EventMap& M, int u) : M_(M), P_(M.polygon()), u_(u) {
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

   private:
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
};

}  // namespace choi
