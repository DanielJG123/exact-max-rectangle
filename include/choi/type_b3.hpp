// Type B3 by the paper's procedure (Section 4.6, Lemma 14; spec/03 3.19).
//
// Z = {u, e, v}: u the top side contact, v a reflex vertex as the right side contact, and the
// bottom-left corner c on the edge e. For a fixed orientation the area over c on the line of
// e is a quadratic, largest at the midpoint of pq (p, q: the line of e with the top line and
// with the right side); when that midpoint is off e, c is the endpoint of e closer to it.
// Gamma_theta(Z) is that rectangle. Following the paper, for the fixed top u and every pair
// (e, v):
// 1. Theta_Z: the orientations in I at which the area of Gamma_theta(Z) is locally maximal.
//    The area is piecewise (midpoint, or one endpoint), continuously differentiable across
//    the switches, so these are the critical points of the pieces where the derivative
//    turns from positive to negative.
// 2. For each theta_Z, if the top-right corner (v_x, u_y) is contained (the top side from u
//    and the right side from v reach it, two ray shots), theta_Z itself; otherwise the two
//    orientations theta_1 <= theta_Z <= theta_2 closest to it at which the corner meets the
//    boundary, by binary search on the event map's list for the pair (C(v, u), whose step
//    corner is this corner a half turn later).
// 3. Each such orientation is kept if Gamma_theta(Z) lies in P: its four sides by six ray
//    shots (from u along the top, from v along the right side, from c along the bottom and
//    the left side). P is simple, so a rectangle whose boundary lies in P lies in P.
//
// O(1) orientations per pair, O(log n) each: O(nk log n) per top, within Lemma 14.
//
// Ends of B3 intervals caused by the other corners (bottom-right, top-left) or by contacts on
// the bottom or left side are breaking configurations of other types and are not reported
// here; the corner ends at theta_1 and theta_2 are reported as endpoints (spec/03 3.18, 3.19).
// The ends of I count as theta_Z where the area still grows towards them (issue #44).
// 4. An end where another vertex w reaches the top side (or the right side) is a breaking
//    configuration of B3 itself (the journal's Fig. 2, B3 row: a second contact on the top
//    side): at the horizontal alignments of u with the vertices it sees (the vertical ones of
//    v), where w lies inside the side, the end is reported if the rectangle lies in P and its
//    area does not decrease towards the end from the side where w is outside the rectangle
//    (spec/03 3.31, review 3).
#pragma once

#include "choi/families.hpp"
#include "choi/type_b.hpp"
#include "prs/field_ray_shooter.hpp"

#include <algorithm>
#include <optional>
#include <set>
#include <tuple>

namespace choi {

class TypeB3 {
   public:
    struct Stats {
        long pairs = 0, theta_z = 0, searches = 0, checks = 0, shots = 0, faces = 0, max_faces = 0;
    };

    // `recompute` is accepted for interface compatibility with the sweep solvers: this
    // procedure keeps no state between orientations, so there is one mode.
    TypeB3(const EventMap& M, int u, bool /*recompute*/ = false, SweepStats* sweep_stats = nullptr,
           Stats* stats = nullptr)
        : M_(M), P_(M.polygon()), u_(u), FR_(M.ray_shooter()), stats_(stats ? stats : &own_) {
        const auto I = DoubleStaircase::tangent_range(P_, u);
        if (!I) throw std::invalid_argument("choi: empty tangent interval");
        I_ = *I;
        top_ends_ = alignments(u, true);
        for (int v = 0; v < P_.size(); ++v) {
            if (v == u || !P_.is_reflex(v) || !M.sees_vertex(u, v)) continue;
            const auto right_ends = alignments(v, false);
            const auto corners = corner_events(v);
            for (int e = 0; e < P_.size(); ++e) run_pair(e, v, right_ends, corners);
        }
        std::sort(out_.begin(), out_.end(), [](const LocalMaxB3& a, const LocalMaxB3& b) {
            return std::tie(a.edge, a.right, a.corner, a.th) < std::tie(b.edge, b.right, b.corner, b.th);
        });
        out_.erase(std::unique(out_.begin(), out_.end(),
                               [](const LocalMaxB3& a, const LocalMaxB3& b) {
                                   return a.edge == b.edge && a.right == b.right && a.corner == b.corner && a.th == b.th;
                               }),
                   out_.end());
        if (sweep_stats) {
            ++sweep_stats->rotations;
            sweep_stats->generated += static_cast<size_t>(stats_->pairs);
            sweep_stats->evaluations += static_cast<size_t>(stats_->checks);
        }
    }
    const std::vector<LocalMaxB3>& maxima() const { return out_; }
    const Stats& stats() const { return *stats_; }

   private:
    enum class Shape { Mid, EndA, EndB };

    struct Sides {
        Frac L, B, R, T;
    };
    static int chart(int q) { return ((q % 4) + 4) % 4; }
    Charts H() const { return Charts{P_}; }

    // The midpoint of pq and its parameter s along e (0 at e's first endpoint, 1 at its second).
    std::pair<Sides, Frac> midpoint(int e, int v, int c) const {
        const Charts h = H();
        const Frac T = h.Y(u_, c), R = h.X(v, c);
        Sides r{Charts::mid(h.x_on(e, c, T), R), Charts::mid(T, h.y_on(e, c, R)), R, T};
        const LocalLin E1 = local_lin(P_.vertex(e), c), E2 = local_lin(P_.vertex(P_.next(e)), c);
        const Poly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
        // s = ((mid - E1) . (E2 - E1)) / |E2 - E1|^2.
        const Frac sx = b_detail::frac_sub(r.L, frac(E1.X)), sy = b_detail::frac_sub(r.B, frac(E1.Y));
        const Frac num{sx.N * sy.D * dX + sy.N * sx.D * dY, sx.D * sy.D};
        const Frac s{num.N, num.D * (dX * dX + dY * dY)};
        return {r, reduced(s)};
    }
    Sides sides(int e, int v, int c, Shape S) const {
        auto [r, s] = midpoint(e, v, c);
        if (S != Shape::Mid) {
            const Charts h = H();
            const int w = S == Shape::EndA ? e : P_.next(e);
            r.L = h.X(w, c);
            r.B = h.Y(w, c);
        }
        for (Frac* f : {&r.L, &r.B, &r.R, &r.T}) *f = reduced(*f);
        return r;
    }
    static Frac area(const Sides& r) {
        const Frac w = b_detail::frac_sub(r.R, r.L), h = b_detail::frac_sub(r.T, r.B);
        return reduced(Frac{w.N * h.N, w.D * h.D * Poly{Rational(1), Rational(0), Rational(1)}});
    }
    // Which piece is active, from the signs of s and s - 1.
    static Shape shape_of(int s_sign, int s1_sign) {
        if (s_sign < 0) return Shape::EndA;
        if (s1_sign > 0) return Shape::EndB;
        return Shape::Mid;
    }
    static int frac_sign_before(const Frac& f, const RealRoot& x) {
        return b_detail::sign_before(f.N, x) * b_detail::sign_before(f.D, x);
    }

    // Orientations in I (as absolute charts) at which a vertex w seen from x is aligned with x:
    // horizontally (on the top side's line through x = u) or vertically (on the right side's
    // line through x = v).
    std::vector<std::pair<Angle, int>> alignments(int x, bool horizontal) const {
        std::vector<std::pair<Angle, int>> out;
        for (int w = 0; w < P_.size(); ++w) {
            if (w == x || !M_.sees_vertex(x, w)) continue;
            for (int qq = I_.first.q; qq <= I_.second.q; ++qq) {
                const int c = chart(qq);
                const LocalLin X = local_lin(P_.vertex(x), c), W = local_lin(P_.vertex(w), c);
                for (const Angle& a : roots_in_quadrant(horizontal ? W.Y - X.Y : W.X - X.X, c)) {
                    const Angle at(qq, a.t);
                    if (I_.first < at && at < I_.second) out.emplace_back(at, w);
                }
            }
        }
        return out;
    }

    // Step 4 for the pair (e, v): ends where another vertex w reaches the top side (top) or the
    // right side (!top), at the alignment angle th.
    void contact_end(int e, int v, const Angle& th, int w, bool top, const std::array<Poly, 3>& g) {
        if (w == u_ || w == v) return;
        const int c = chart(th.q);
        const Frac s = midpoint(e, v, c).second;
        if (sign_at(s.D, th.t) == 0) return;
        const Frac s1 = reduced(b_detail::frac_sub(s, frac(Poly{Rational(1)})));
        const Shape before = shape_of(frac_sign_before(s, th.t), frac_sign_before(s1, th.t));
        const Shape after = shape_of(sign_after(s, th.t), sign_after(s1, th.t));
        const FieldValue sv = value_at(s, th.t);
        const Sides r = sides(e, v, c, shape_of(sgn(sv), sgn(sv - FieldValue(1))));
        for (const Frac* f : {&r.L, &r.B, &r.R, &r.T})
            if (sign_at(f->D, th.t) == 0) return;
        const LocalLin W = local_lin(P_.vertex(w), c);
        // w strictly inside the side.
        if (top) {
            const FieldValue wx = value_at(W.X, th.t);
            if (!(sgn(wx - value_at(r.L, th.t)) > 0 && sgn(value_at(r.R, th.t) - wx) > 0)) return;
        } else {
            const FieldValue wy = value_at(W.Y, th.t);
            if (!(sgn(wy - value_at(r.B, th.t)) > 0 && sgn(value_at(r.T, th.t) - wy) > 0)) return;
        }
        // The side where w is outside the rectangle: above the top line, right of the right
        // side's line.
        const LocalLin X = local_lin(P_.vertex(top ? u_ : v), c);
        const Poly out = top ? trim(W.Y - X.Y) : trim(W.X - X.X);
        const bool feasible_after = sign_after(out, th.t) > 0, feasible_before = b_detail::sign_before(out, th.t) > 0;
        bool report = false;
        if (feasible_after && sign_after(g[static_cast<int>(after)], th.t) <= 0) report = true;
        if (feasible_before && b_detail::sign_before(g[static_cast<int>(before)], th.t) >= 0) report = true;
        if (report) check(e, v, th, true);
    }

    // The corner events of (u, v) in I (C(v, u) a half turn later), with whether the top-right
    // corner (v_x, u_y) lies in P just before and just after each.
    struct CornerEvent {
        Angle th;
        bool before, after;
    };
    std::vector<CornerEvent> corner_events(int v) const {
        std::vector<Angle> at;
        for (const auto& c : M_.C(v, u_))
            for (int k = -1; k <= 2; ++k) {
                const Angle a(c.th.q - 2 + 4 * k, c.th.t);
                if (I_.first < a && a < I_.second) at.push_back(a);
            }
        std::sort(at.begin(), at.end());
        at.erase(std::unique(at.begin(), at.end()), at.end());
        std::vector<CornerEvent> out;
        for (size_t i = 0; i < at.size(); ++i) {
            const Angle lo = i > 0 ? at[i - 1] : I_.first, hi = i + 1 < at.size() ? at[i + 1] : I_.second;
            out.push_back({at[i], corner_contained(v, angle_between(lo, at[i])), corner_contained(v, angle_between(at[i], hi))});
        }
        return out;
    }

    void run_pair(int e, int v, const std::vector<std::pair<Angle, int>>& right_ends, const std::vector<CornerEvent>& corners) {
        ++stats_->pairs;
        for (int qq = I_.first.q; qq <= I_.second.q; ++qq) {
            const int c = chart(qq);
            const bool first = qq == I_.first.q, last = qq == I_.second.q;
            const RealRoot lo = first ? I_.first.t : RealRoot(Rational(0));
            if (last && !(lo < I_.second.t)) continue;
            const Frac s = midpoint(e, v, c).second;
            const Frac s1 = reduced(b_detail::frac_sub(s, frac(Poly{Rational(1)})));
            std::array<Poly, 3> g;
            std::array<Frac, 3> A;
            for (int k = 0; k < 3; ++k) A[k] = area(sides(e, v, c, static_cast<Shape>(k)));
            // Pruned mode (largest(), area_bounds.hpp): every candidate here has the area of one
            // of the three shapes, so the chart is skipped if all three are bounded below the floor.
            if (const RealRoot* floor = area_floor()) {
                Rational lo_q = rational_below(lo);
                if (lo_q < 0) lo_q = 0;
                const std::optional<Rational> hi_q = last ? std::optional<Rational>(rational_above(I_.second.t)) : std::nullopt;
                const double fl = lower_double(*floor);
                bool below = true;
                for (int k = 0; k < 3 && below; ++k) {
                    const auto ub = area_upper_bound(A[k].N, A[k].D, lo_q, hi_q);
                    below = ub && *ub < fl;
                }
                if (below) continue;
            }
            for (int k = 0; k < 3; ++k) g[k] = trim(derivative(A[k].N) * A[k].D - A[k].N * derivative(A[k].D));
            std::set<RealRoot> seen;
            for (int k = 0; k < 3; ++k) {
                if (g[k].size() < 2) continue;
                for (const auto& x : RealRoot::real_roots(g[k])) {
                    if (first ? !(x > lo) : !(x >= lo)) continue;  // the open interval I
                    if (last && !(x < I_.second.t)) continue;
                    if (sign_at(s.D, x) == 0) continue;  // p or q undefined: no rectangle
                    const Shape before = shape_of(frac_sign_before(s, x), frac_sign_before(s1, x));
                    const Shape after = shape_of(sign_after(s, x), sign_after(s1, x));
                    if (static_cast<int>(before) != k && static_cast<int>(after) != k) continue;
                    // Only a root processed for an active shape counts as seen: an inactive
                    // shape's root at the same angle must not hide it (review 3).
                    if (!seen.insert(x).second) continue;
                    if (!(b_detail::sign_before(g[static_cast<int>(before)], x) > 0 &&
                          sign_after(g[static_cast<int>(after)], x) < 0))
                        continue;
                    ++stats_->theta_z;
                    candidate(e, v, Angle(qq, x));
                }
            }
            // The ends of I as theta_Z (issue #44): where the area still grows towards an end of I,
            // the largest rectangle of the pair on that side is at I's end, and the corner end
            // nearest it inside I is a candidate, as for a theta_Z. (The rectangle at I's end
            // itself is a breaking configuration of another type.)
            auto end_of_I = [&](const RealRoot& t, bool at_start) {
                if (sign_at(s.D, t) == 0) return;
                const Shape k = at_start ? shape_of(sign_after(s, t), sign_after(s1, t))
                                         : shape_of(frac_sign_before(s, t), frac_sign_before(s1, t));
                const Poly& gk = g[static_cast<int>(k)];
                const bool grows = at_start ? sign_after(gk, t) < 0 : b_detail::sign_before(gk, t) > 0;
                if (!grows) return;
                const Angle th(qq, t);
                if (corner_contained(v, th)) return;
                ++stats_->theta_z;
                candidate(e, v, th);
            };
            if (first) end_of_I(lo, true);
            if (last) end_of_I(I_.second.t, false);
            // Every corner end (issue #45): where the corner's containment changes and the area
            // falls into the side where the corner is contained, the end is a candidate, even
            // when a local minimum lies between it and the nearest theta_Z (the paper takes the
            // corner ends nearest each theta_Z only).
            for (const CornerEvent& ce : corners) {
                if (ce.th.q != qq || ce.before == ce.after || sign_at(s.D, ce.th.t) == 0) continue;
                const Shape kb = shape_of(frac_sign_before(s, ce.th.t), frac_sign_before(s1, ce.th.t));
                const Shape ka = shape_of(sign_after(s, ce.th.t), sign_after(s1, ce.th.t));
                const bool falls = ce.after ? sign_after(g[static_cast<int>(ka)], ce.th.t) <= 0
                                            : b_detail::sign_before(g[static_cast<int>(kb)], ce.th.t) >= 0;
                if (falls) check(e, v, ce.th, true);
            }
            for (const auto& [a, w] : top_ends_)
                if (a.q == qq) contact_end(e, v, a, w, true, g);
            for (const auto& [a, w] : right_ends)
                if (a.q == qq) contact_end(e, v, a, w, false, g);
        }
    }

    // Step 2 for one theta_Z.
    void candidate(int e, int v, const Angle& th) {
        if (corner_contained(v, th)) {
            check(e, v, th, false);
            return;
        }
        ++stats_->searches;
        const auto& list = M_.C(v, u_);
        if (list.empty()) return;
        // phi = th + pi in [0, 2pi) and k full turns.
        const int q2 = th.q + 2, k = (q2 >= 0 ? q2 / 4 : -((-q2 + 3) / 4));
        const Angle phi(q2 - 4 * k, th.t);
        auto it = std::lower_bound(list.begin(), list.end(), phi,
                                   [](const EventMap::CEntry& a, const Angle& b) { return a.th < b; });
        auto back = [&](const Angle& a, int turns) { return Angle(a.q - 2 + 4 * (k + turns), a.t); };
        const Angle next = it == list.end() ? back(list.front().th, 1) : back(it->th, 0);
        const Angle prev = it == list.begin() ? back(list.back().th, -1) : back(std::prev(it)->th, 0);
        for (const Angle& a : {prev, next})
            if (I_.first < a && a < I_.second) check(e, v, a, true);
    }

    // The FieldValues of a local point and of a vertex at th, and world coordinates.
    struct At {
        const TypeB3& self;
        const Angle& th;
        FieldValue tf, s;
        At(const TypeB3& b, const Angle& a)
            : self(b), th(a), tf(FieldValue::generator(a.t)), s(FieldValue(1) + tf * tf) {}
        std::pair<FieldValue, FieldValue> world(const FieldValue& X, const FieldValue& Y) const {
            FieldValue x = (X - tf * Y) / s, y = (Y + tf * X) / s;
            for (int i = 0; i < chart(th.q); ++i) {
                FieldValue nx = -y;
                y = x;
                x = nx;
            }
            return {x, y};
        }
        std::pair<FieldValue, FieldValue> vertex(int w) const {
            const prs::Point& p = self.P_.vertex(w);
            return {FieldValue(p.x), FieldValue(p.y)};
        }
    };
    bool reaches_from_vertex(int w, const std::pair<FieldValue, FieldValue>& a,
                             const std::pair<FieldValue, FieldValue>& b) const {
        const auto h = FR_.shoot_from_vertex(w, b.first - a.first, b.second - a.second);
        count_shot(h.faces_visited);
        return h.reaches(FieldValue(1));
    }
    bool reaches_from_edge(int e, const std::pair<FieldValue, FieldValue>& a,
                           const std::pair<FieldValue, FieldValue>& b) const {
        const auto h = FR_.shoot_from_edge(e, a.first, a.second, b.first - a.first, b.second - a.second);
        count_shot(h.faces_visited);
        return h.reaches(FieldValue(1));
    }
    void count_shot(long faces) const {
        ++stats_->shots;
        stats_->faces += faces;
        stats_->max_faces = std::max(stats_->max_faces, faces);
    }

    // The corner (v_x, u_y): u left of it, v below it, and both sides reach it.
    bool corner_contained(int v, const Angle& th) const {
        const int c = chart(th.q);
        const LocalLin U = local_lin(P_.vertex(u_), c), V = local_lin(P_.vertex(v), c);
        const FieldValue ux = value_at(U.X, th.t), uy = value_at(U.Y, th.t), vx = value_at(V.X, th.t),
                         vy = value_at(V.Y, th.t);
        if (sgn(vx - ux) <= 0 || sgn(uy - vy) <= 0) return false;
        const At at(*this, th);
        const auto tr = at.world(vx, uy);
        return reaches_from_vertex(u_, at.vertex(u_), tr) && reaches_from_vertex(v, at.vertex(v), tr);
    }

    // Step 3: Gamma_theta(Z) at th, with the piece active there, lies in P with its contacts.
    void check(int e, int v, const Angle& th, bool endpoint) {
        ++stats_->checks;
        const int c = chart(th.q);
        const Frac s = midpoint(e, v, c).second;
        if (sign_at(s.D, th.t) == 0) return;
        const FieldValue sv = value_at(s, th.t);
        const Shape S = shape_of(sgn(sv), sgn(sv - FieldValue(1)));
        const Sides r = sides(e, v, c, S);
        for (const Frac* f : {&r.L, &r.B, &r.R, &r.T})
            if (sign_at(f->D, th.t) == 0) return;
        const FieldValue L = value_at(r.L, th.t), B = value_at(r.B, th.t), R = value_at(r.R, th.t),
                         T = value_at(r.T, th.t);
        if (sgn(R - L) <= 0 || sgn(T - B) <= 0) return;
        const LocalLin U = local_lin(P_.vertex(u_), c), V = local_lin(P_.vertex(v), c);
        const FieldValue ux = value_at(U.X, th.t), vy = value_at(V.Y, th.t);
        // Side contacts strictly inside their sides.
        if (!(sgn(ux - L) > 0 && sgn(R - ux) > 0 && sgn(vy - B) > 0 && sgn(T - vy) > 0)) return;
        const int w = S == Shape::Mid ? -1 : S == Shape::EndA ? e : P_.next(e);
        if (w == u_ || w == v) return;
        const At at(*this, th);
        const auto TL = at.world(L, T), TR = at.world(R, T), BL = at.world(L, B), BR = at.world(R, B);
        const auto Uw = at.vertex(u_), Vw = at.vertex(v);
        const bool ok = reaches_from_vertex(u_, Uw, TR) && reaches_from_vertex(u_, Uw, TL) &&
                        reaches_from_vertex(v, Vw, TR) && reaches_from_vertex(v, Vw, BR) &&
                        (w >= 0 ? reaches_from_vertex(w, BL, BR) && reaches_from_vertex(w, BL, TL)
                                : reaches_from_edge(e, BL, BR) && reaches_from_edge(e, BL, TL));
        if (!ok) return;
        const FieldValue a = (R - L) * (T - B) / at.s;
        out_.push_back({u_, w >= 0 ? -1 : e, v, w, th, a.to_root(), endpoint, {L, B, R, T}});
    }

    const EventMap& M_;
    const prs::SimplePolygon& P_;
    int u_;
    std::pair<Angle, Angle> I_;
    std::vector<std::pair<Angle, int>> top_ends_;  // step 4: u's horizontal alignments in I
    prs::FieldRayShooter<FieldValue> FR_;
    Stats own_;
    Stats* stats_;
    std::vector<LocalMaxB3> out_;
};

}  // namespace choi
