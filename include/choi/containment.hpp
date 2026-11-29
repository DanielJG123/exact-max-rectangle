// Exact containment of an axis-aligned rectangle (in the axes C_theta) in P by O(1) ray shots,
// for the paper's O(log n) feasibility checks (spec/03 3.19, 3.20).
//
// Each side of the rectangle has a known point on the boundary of P (a side contact vertex,
// or a corner on its edge or at a vertex). From that point the side is shot towards both of
// its ends (prs::FieldRayShooter, coordinates in Q(t)); the side lies in P exactly when every
// shot reaches its end. P is simple, so a rectangle whose boundary lies in P lies in P.
#pragma once

#include "choi/area_bounds.hpp"
#include "prs/field_ray_shooter.hpp"

#include <stdexcept>

namespace choi {

class RectangleContainment {
   public:
    using FP = std::pair<FieldValue, FieldValue>;
    // A point of the boundary of P on a side: a vertex, or a point of an edge.
    struct Source {
        bool vertex;
        int index;
        FP local;  // local coordinates at the orientation
    };
    struct Stats {
        long checks = 0, shots = 0, faces = 0, max_faces = 0;
    };

    // `shooter` must be built on the vertex list of P in P's own numbering
    // (EventMap::ray_shooter()), so that P's indices are its input indices.
    explicit RectangleContainment(const prs::RayShooter& shooter) : FR_(shooter) {}

    // The rectangle [L, R] x [B, T] at th, with one boundary point per side (top, right,
    // bottom, left). Sides must be positive.
    bool contains(const Angle& th, const FieldValue& L, const FieldValue& B, const FieldValue& R, const FieldValue& T,
                  const Source& top, const Source& right, const Source& bottom, const Source& left, Stats* stats) const {
        if (stats) ++stats->checks;
        if (sgn(R - L) <= 0 || sgn(T - B) <= 0) return false;
        const FieldValue tf = FieldValue::generator(th.t), s = FieldValue(1) + tf * tf;
        const int q = ((th.q % 4) + 4) % 4;
        auto world = [&](const FP& p) {
            FieldValue x = (p.first - tf * p.second) / s, y = (p.second + tf * p.first) / s;
            for (int i = 0; i < q; ++i) {
                FieldValue nx = -y;
                y = x;
                x = nx;
            }
            return FP{x, y};
        };
        auto side = [&](const Source& src, const FP& a, const FP& b) {
            const FP o = world(src.local);
            for (const FP* end : {&a, &b}) {
                const FP e = world(*end);
                const FieldValue dx = e.first - o.first, dy = e.second - o.second;
                if (sgn(dx) == 0 && sgn(dy) == 0) continue;  // the source is this end
                prs::FieldHit<FieldValue> h;
                try {
                    h = src.vertex ? FR_.shoot_from_vertex(src.index, dx, dy)
                                   : FR_.shoot_from_edge(src.index, o.first, o.second, dx, dy);
                } catch (const std::invalid_argument&) {
                    return false;  // the source is not on its edge: not a contact
                }
                if (stats) {
                    ++stats->shots;
                    stats->faces += h.faces_visited;
                    stats->max_faces = std::max(stats->max_faces, h.faces_visited);
                }
                if (!h.reaches(FieldValue(1))) return false;
            }
            return true;
        };
        const FP TL{L, T}, TR{R, T}, BR{R, B}, BL{L, B};
        return side(top, TL, TR) && side(right, TR, BR) && side(bottom, BL, BR) && side(left, BL, TL);
    }

   private:
    prs::FieldRayShooter<FieldValue> FR_;
};

namespace containment_detail {

// Whether the closed box [L, R] x [B, T] (left, bottom, right, top in the axes at th) lies in
// the closed polygon Q, exactly in Q(t) (issue #3: on collinear input a type's conditions can
// admit a rectangle outside Q, lattice 26). No edge of Q meets the open box, and its centre is
// inside Q. O(n); run only on candidates that could become an answer or raise the floor.
inline bool box_in_polygon(const prs::SimplePolygon& Q, const Angle& th, const std::array<FieldValue, 4>& box) {
    const auto& [L, B, R, T] = box;
    if (!(L < R) || !(B < T)) return false;
    const int n = Q.size();
    std::vector<LocalValue> V;
    V.reserve(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) V.push_back(local_at(Q.vertex(i), th));
    // The closed segment ab meets the open box: s in [0, 1] with L < x(s) < R and B < y(s) < T.
    auto meets = [&](const LocalValue& a, const LocalValue& b) {
        FieldValue lo(0), hi(1);
        bool lo_open = false, hi_open = false;
        auto clip = [&](const FieldValue& p0, const FieldValue& d, const FieldValue& lim, bool upper) {
            const int sd = sgn(d);
            if (sd == 0) return upper ? p0 < lim : p0 > lim;
            const FieldValue t = (lim - p0) / d;
            if (upper == (sd > 0)) {
                if (t < hi || (t == hi && !hi_open)) hi = t, hi_open = true;
            } else if (t > lo || (t == lo && !lo_open)) {
                lo = t, lo_open = true;
            }
            return true;
        };
        const FieldValue dx = b.x - a.x, dy = b.y - a.y;
        if (!clip(a.x, dx, L, false) || !clip(a.x, dx, R, true) || !clip(a.y, dy, B, false) || !clip(a.y, dy, T, true))
            return false;
        return lo < hi || (lo == hi && !lo_open && !hi_open);
    };
    for (int i = 0; i < n; ++i)
        if (meets(V[static_cast<size_t>(i)], V[static_cast<size_t>(Q.next(i))])) return false;
    const FieldValue cx = (L + R) / FieldValue(2), cy = (B + T) / FieldValue(2);
    bool inside = false;  // crossing number; the centre is not on the boundary here
    for (int i = 0; i < n; ++i) {
        const auto& a = V[static_cast<size_t>(i)];
        const auto& b = V[static_cast<size_t>(Q.next(i))];
        if ((a.y > cy) != (b.y > cy) && a.x + (cy - a.y) * (b.x - a.x) / (b.y - a.y) > cx) inside = !inside;
    }
    return inside;
}

// Whether p certainly has no root in [lo, hi] (a ball evaluation; false when unsure).
inline bool root_free(const Poly& p, const Rational& lo, const Rational& hi) {
    arb_poly_t a;
    arb_poly_init(a);
    area_bound_detail::to_arb_poly(a, p);
    arf_t l, h;
    arf_init(l);
    arf_init(h);
    fmpq_t q;
    fmpq_init(q);
    detail::to_fmpq(q, lo);
    arf_set_fmpq(l, q, 64, ARF_RND_DOWN);
    detail::to_fmpq(q, hi);
    arf_set_fmpq(h, q, 64, ARF_RND_UP);
    arb_t x, y;
    arb_init(x);
    arb_init(y);
    arb_set_interval_arf(x, l, h, 64);
    arb_poly_evaluate(y, a, x, 64);
    const bool free = !arb_contains_zero(y);
    arb_clear(x);
    arb_clear(y);
    fmpq_clear(q);
    arf_clear(l);
    arf_clear(h);
    arb_poly_clear(a);
    return free;
}
inline bool inside_on_side(const prs::SimplePolygon& P, const prs::RayShooter& rays,
                           const Angle& at, const std::array<Frac, 4>& sides, int side) {
    const RealRoot& t0 = at.t;
    const int c = at.quadrant();
    const auto& [Lf, Bf, Rf, Tf] = sides;
    const int n = P.size();
    std::vector<Poly> events;
    for (const Frac* f : {&Lf, &Bf, &Rf, &Tf}) events.push_back(f->D);
    // A box can collapse before its sides or corners meet another boundary feature.
    events.push_back(Rf.N * Lf.D - Lf.N * Rf.D);
    events.push_back(Tf.N * Bf.D - Bf.N * Tf.D);
    for (int w = 0; w < n; ++w) {
        const LocalLin V = local_lin(P.vertex(w), c);
        for (const Frac* f : {&Lf, &Rf}) events.push_back(V.X * f->D - f->N);
        for (const Frac* f : {&Bf, &Tf}) events.push_back(V.Y * f->D - f->N);
    }
    const std::array<std::pair<const Frac*, const Frac*>, 4> corner{{{&Lf, &Tf}, {&Rf, &Tf}, {&Rf, &Bf}, {&Lf, &Bf}}};
    for (int e = 0; e < n; ++e) {
        const LocalLin E1 = local_lin(P.vertex(e), c), E2 = local_lin(P.vertex(P.next(e)), c);
        const Poly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
        for (const auto& [fx, fy] : corner)  // cross(E2 - E1, C - E1), times fx.D fy.D
            events.push_back(dX * (fy->N - E1.Y * fy->D) * fx->D - dY * (fx->N - E1.X * fx->D) * fy->D);
    }
    // A rational sample ts on the interval's side with no root of any event polynomial
    // between t0 and ts. The polynomials vanishing at t0 (the contacts there) are isolated
    // exactly; the others are shown root-free on the window by ball evaluation, which is
    // fast, with the window halved when it is inconclusive and an exact isolation as the
    // last resort.
    auto nearest = [&](const Poly& p, std::optional<RealRoot>& near) {
        for (const auto& r : RealRoot::real_roots(p)) {
            if (side > 0 ? !(r > t0) : !(r < t0)) continue;
            if (!near || (side > 0 ? r < *near : r > *near)) near = r;
        }
    };
    std::optional<RealRoot> near;
    std::vector<Poly> others;
    for (const Poly& p0 : events) {
        Poly p = trim(p0);
        if (p.size() < 2) continue;
        if (sign_at(p, t0) == 0) nearest(p, near);
        else others.push_back(std::move(p));
    }
    const Rational t0_below = rational_strictly_below(t0), t0_above = rational_strictly_above(t0);
    const Rational t0_lo = choi::rational_below(t0), t0_hi = choi::rational_above(t0);  // t0_lo <= t0 <= t0_hi
    auto sample = [&] {
        return side > 0 ? (near ? rational_between(t0, *near) : t0_above) : (near ? rational_between(*near, t0) : t0_below);
    };
    Rational ts = sample();
    for (const Poly& p : others) {
        for (int halvings = 0;; ++halvings) {
            // The closed window from t0 to ts, widened to rationals around t0: tight ones
            // (t0_below and t0_above are a unit off, and with them the window held most
            // polynomials' other roots, so almost every check fell through to an exact
            // isolation; spec/03 3.36).
            const Rational lo = side > 0 ? t0_lo : ts, hi = side > 0 ? ts : t0_hi;
            if (root_free(p, lo, hi)) break;
            if (halvings == 24) {  // inconclusive: isolate exactly and move the window's end
                nearest(p, near);
                // Only ever towards t0: the polynomials before p were cleared up to ts.
                const Rational t1 = sample();
                if (side > 0 ? t1 < ts : t1 > ts) ts = t1;
                break;
            }
            ts = side > 0 ? rational_between(t0, RealRoot(ts)) : rational_between(RealRoot(ts), t0);
        }
    }
    // An explicit Rational: an auto return would be a gmpxx expression over temporaries.
    auto eval = [&](const Poly& p) {
        Rational v = 0;
        for (auto i = p.rbegin(); i != p.rend(); ++i) v = v * ts + *i;
        return v;
    };
    auto sample_side = [&](const Frac& f) -> Rational { return eval(f.N) / eval(f.D); };
    const Rational L = sample_side(Lf), B = sample_side(Bf), R = sample_side(Rf), T = sample_side(Tf);
    if (!(L < R && B < T)) return false;
    // World coordinates: x = (X - tY) / (1 + t^2), y = (Y + tX) / (1 + t^2), then c quarter turns.
    const Rational den = 1 + ts * ts;
    auto world = [&](const Rational& X, const Rational& Y) {
        Rational x = (X - ts * Y) / den, y = (Y + ts * X) / den;
        for (int i = 0; i < c; ++i) {
            const Rational nx = -y;
            y = x;
            x = nx;
        }
        return prs::Point(x, y);
    };
    const std::array<prs::Point, 4> q{world(L, B), world(R, B), world(R, T), world(L, T)};
    for (int k = 0; k < 4; ++k)
        if (!rays.segment_inside(q[static_cast<size_t>(k)], q[static_cast<size_t>((k + 1) % 4)])) return false;
    return true;
}

}  // namespace containment_detail

}  // namespace choi
