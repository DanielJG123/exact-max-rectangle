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
#include <atomic>
#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <set>
#include <tuple>
#include <stdexcept>
#include <string>

namespace choi {

class TypeB3 {
   public:
    struct Stats {
        long pairs = 0, theta_z = 0, searches = 0, checks = 0, shots = 0, faces = 0, max_faces = 0;
        long root_skips = 0;  // shape derivatives with no root in I, not isolated (#150)
        long arb_misses = 0;      // vertex shots the ball walk proved to stop short (no exact walk)
        long arb_reaches = 0;     // vertex shots the ball walk proved to pass their corner
        long arb_disagreements = 0;  // with cross_check_arb(): a ball decision the exact walk contradicts
        long mid_skips = 0;  // Mid derivatives with no root where Mid is active, not isolated (#150)
    };
    // Tests: run the exact walk after every ball-walk decision too, counting disagreements.
    static std::atomic<bool>& cross_check_arb() {
        static std::atomic<bool> on{false};
        return on;
    }

    // Tests: turn off the Mid-region skip (mid_root_free) to compare the maxima with and without it.
    static std::atomic<bool>& mid_region_skip() {
        static std::atomic<bool> on{true};
        return on;
    }

    class Top;

    // `recompute` is accepted for interface compatibility with the sweep solvers: this
    // procedure keeps no state between orientations, so there is one mode.
    // reached_v, reached_e (issue #186): if given, only the reflex v and edges e marked nonzero
    // are tried. A B3 rectangle has v on its right side and its bottom-left corner on e, so one
    // that no rectangle as large as the optimum can touch cannot give it. Each mask has one entry
    // per vertex of M's polygon (edge i runs from vertex i to next(i)); std::invalid_argument
    // otherwise.
    TypeB3(const EventMap& M, int u, bool /*recompute*/ = false, SweepStats* sweep_stats = nullptr,
           Stats* stats = nullptr, const std::vector<char>* reached_v = nullptr,
           const std::vector<char>* reached_e = nullptr)
        : M_(M), P_(M.polygon()), u_(u), stats_(stats ? stats : &own_), reached_e_(reached_e) {
        check_mask(reached_v, "reached_v");
        check_mask(reached_e, "reached_e");
        own_top_ = std::make_unique<Top>(M, u);
        top_ = own_top_.get();
        init_bounds();
        for (int v = 0; v < P_.size(); ++v) {
            if (v == u || !P_.is_reflex(v) || !M.sees_vertex(u, v)) continue;
            if (reached_v && !(*reached_v)[static_cast<size_t>(v)]) continue;
            run_for_v(v);
        }
        finish(sweep_stats);
    }

    // One right-contact vertex v for top vertex u, sharing u's setup `top` (built once per u
    // and read-only, so tasks on several threads may share it). Gives largest_all() finer
    // tasks (issue #105).
    TypeB3(const EventMap& M, int u, int v, const Top& top, const std::vector<char>* reached_e = nullptr)
        : M_(M), P_(M.polygon()), u_(u), top_(&top), stats_(&own_), reached_e_(reached_e) {
        check_mask(reached_e, "reached_e");
        if (v != u && P_.is_reflex(v) && M.sees_vertex(u, v)) {
            init_bounds();
            run_for_v(v);
        }
        finish(nullptr);
    }
    const std::vector<LocalMaxB3>& maxima() const { return out_; }
    const Stats& stats() const { return *stats_; }

   private:
    enum class Shape { Mid, EndA, EndB };

    struct Sides {
        Frac L, B, R, T;
    };
    struct ChartData {
        Frac s, s1;
        std::array<Sides, 3> sides;
        std::array<Frac, 3> A;
        std::array<Poly, 3> g;
        bool has_g = false;
    };
    struct VecBound {
        double d2_ub = 0;   // upper bound on dx^2 + dy^2
        double x2_ub = 0;   // upper bound on dx^2
        double y2_ub = 0;   // upper bound on dy^2
        int prod_sgn = 0;   // sign of dx * dy (exact)
    };
    static int chart(int q) { return ((q % 4) + 4) % 4; }
    Charts H() const { return Charts{P_}; }

    static double lower_sq_double(const RealRoot& r) {
        arb_t x, sq;
        arb_init(x);
        arb_init(sq);
        r.enclosure(x, 64);
        arb_sqr(sq, x, 64);
        arf_t lb;
        arf_init(lb);
        arb_get_lbound_arf(lb, sq, 64);
        const double d = arf_get_d(lb, ARF_RND_DOWN);
        arf_clear(lb);
        arb_clear(sq);
        arb_clear(x);
        return d;
    }

    static VecBound vec_bound(const prs::Point& from, const prs::Point& to) {
        const Rational dx = to.x - from.x, dy = to.y - from.y;
        VecBound b;
        b.prod_sgn = sgn(dx) * sgn(dy);
        fmpq_t fq;
        fmpq_init(fq);
        arb_t ax, ay, ax2, ay2, ad2;
        arb_init(ax);
        arb_init(ay);
        arb_init(ax2);
        arb_init(ay2);
        arb_init(ad2);
        arf_t ub;
        arf_init(ub);
        detail::to_fmpq(fq, dx);
        arb_set_fmpq(ax, fq, 64);
        detail::to_fmpq(fq, dy);
        arb_set_fmpq(ay, fq, 64);
        arb_sqr(ax2, ax, 64);
        arb_sqr(ay2, ay, 64);
        arb_add(ad2, ax2, ay2, 64);
        arb_get_ubound_arf(ub, ax2, 64);
        b.x2_ub = arf_get_d(ub, ARF_RND_UP);
        arb_get_ubound_arf(ub, ay2, 64);
        b.y2_ub = arf_get_d(ub, ARF_RND_UP);
        arb_get_ubound_arf(ub, ad2, 64);
        b.d2_ub = arf_get_d(ub, ARF_RND_UP);
        arf_clear(ub);
        arb_clear(ax);
        arb_clear(ay);
        arb_clear(ax2);
        arb_clear(ay2);
        arb_clear(ad2);
        fmpq_clear(fq);
        return b;
    }

    // Rigorous upper bound on max_{phi in [0, pi/2]} ((to - from) . axis)^2 in chart c.
    // local_lin rotates (dx, dy) clockwise c times: even c preserves (x^2, y^2) and sign(dx*dy);
    // odd c swaps (x^2, y^2) and negates sign(dx*dy).
    static double chart_proj_x_sq_ub(const VecBound& b, int c) {
        const int ps = (c & 1) ? -b.prod_sgn : b.prod_sgn;
        if (ps > 0) return b.d2_ub;
        return std::max(b.x2_ub, b.y2_ub);
    }
    static double chart_proj_y_sq_ub(const VecBound& b, int c) {
        const int ps = (c & 1) ? -b.prod_sgn : b.prod_sgn;
        if (ps < 0) return b.d2_ub;
        return std::max(b.x2_ub, b.y2_ub);
    }
    static double mul_up(double a, double b) {
        const double p = a * b;
        if (!std::isfinite(p)) return p;
        return std::nextafter(p, std::numeric_limits<double>::infinity());
    }

   public:
    // The setup that depends only on (M, u): the tangent interval I, u's horizontal alignments
    // in I, double bounds on the vectors from u to every vertex, and the exact ray shooter.
    // Immutable once built: the ray shooter's queries are const and keep their state per call.
    class Top {
       public:
        Top(const EventMap& M, int u) : FR(M.ray_shooter()), walker_arb(M.ray_shooter().mesh()) {
            const auto J = DoubleStaircase::tangent_range(M.polygon(), u);
            if (!J) throw std::invalid_argument("choi: empty tangent interval");
            I = *J;
            top_ends = alignments_in(M, I, u, true);
            const prs::SimplePolygon& P = M.polygon();
            const prs::Point& U = P.vertex(u);
            u_bounds.resize(static_cast<size_t>(P.size()));
            for (int i = 0; i < P.size(); ++i) u_bounds[static_cast<size_t>(i)] = vec_bound(P.vertex(i), U);
        }
        std::pair<Angle, Angle> I;
        std::vector<std::pair<Angle, int>> top_ends;  // step 4: u's horizontal alignments in I
        std::vector<VecBound> u_bounds;
        prs::FieldRayShooter<FieldValue> FR;
        prs::MeshWalker<ArbFilterFT> walker_arb;  // speculative ball walks (issue #160)
    };

   private:
    void init_bounds() {
        const RealRoot* floor = area_floor();
        if (!floor) return;
        floor_lb_ = lower_double(*floor);
        floor_sq_lb_ = lower_sq_double(*floor);
        has_floor_bound_ = std::isfinite(floor_sq_lb_) && floor_sq_lb_ > 0.0;
    }

    void check_mask(const std::vector<char>* mask, const char* name) const {
        if (mask && mask->size() != static_cast<size_t>(P_.size()))
            throw std::invalid_argument(std::string("choi: TypeB3 ") + name + " needs one entry per polygon vertex");
    }

    void run_for_v(int v) {
        const auto right_ends = alignments(v, false);
        const auto corners = corner_events(v);
        std::vector<VecBound> v_bounds;
        if (has_floor_bound_) {
            const int n = P_.size();
            v_bounds.resize(static_cast<size_t>(n));
            const prs::Point& V = P_.vertex(v);
            for (int i = 0; i < n; ++i) v_bounds[static_cast<size_t>(i)] = vec_bound(P_.vertex(i), V);
        }
        for (int e = 0; e < P_.size(); ++e) {
            if (reached_e_ && !(*reached_e_)[static_cast<size_t>(e)]) continue;
            if (has_floor_bound_) {
                const int e2 = P_.next(e);
                const double u_d2 = std::max(top_->u_bounds[static_cast<size_t>(e)].d2_ub,
                                             top_->u_bounds[static_cast<size_t>(e2)].d2_ub);
                const double v_d2 = std::max(v_bounds[static_cast<size_t>(e)].d2_ub,
                                             v_bounds[static_cast<size_t>(e2)].d2_ub);
                const double prod_ub = mul_up(u_d2, v_d2);
                if (std::isfinite(prod_ub) && prod_ub < floor_sq_lb_) continue;
            }
            run_pair(e, v, right_ends, corners, has_floor_bound_ ? &v_bounds : nullptr);
        }
    }

    void finish(SweepStats* sweep_stats) {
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
    static Frac area(const Sides& r) {
        const Frac w = b_detail::frac_sub(r.R, r.L), h = b_detail::frac_sub(r.T, r.B);
        return reduced(Frac{w.N * h.N, w.D * h.D * Poly{Rational(1), Rational(0), Rational(1)}});
    }
    // Area for EndA/EndB: L, B, R, T all have denominator 1 and degree <= 1, so w*h has rational
    // linear factors and cannot share a nonconstant factor with the irreducible 1 + t^2.
    static Frac area_linear(const Sides& r) {
        const Poly w = trim(r.R.N - r.L.N), h = trim(r.T.N - r.B.N);
        const Poly num = w * h;
        if (num.empty()) return {Poly{}, Poly{Rational(1)}};
        return {num, Poly{Rational(1), Rational(0), Rational(1)}};
    }
    ChartData build_chart(int e, int v, int c) const {
        ChartData cd;
        auto [mid_r, s] = midpoint(e, v, c);
        // R and T have denominator 1 (linear polynomials); only L and B need reduction.
        mid_r.L = reduced(mid_r.L);
        mid_r.B = reduced(mid_r.B);
        cd.s = std::move(s);
        // Since gcd(s.N, s.D) = 1, gcd(s.N - s.D, s.D) = 1; no extra GCD needed.
        Poly s1N = trim(cd.s.N - cd.s.D);
        cd.s1 = s1N.empty() ? Frac{Poly{}, Poly{Rational(1)}} : Frac{std::move(s1N), cd.s.D};
        const Charts h = H();
        const Frac& R = mid_r.R;
        const Frac& T = mid_r.T;
        const int e2 = P_.next(e);
        cd.sides[static_cast<int>(Shape::Mid)] = mid_r;
        cd.sides[static_cast<int>(Shape::EndA)] = Sides{h.X(e, c), h.Y(e, c), R, T};
        cd.sides[static_cast<int>(Shape::EndB)] = Sides{h.X(e2, c), h.Y(e2, c), R, T};
        cd.A[static_cast<int>(Shape::Mid)] = area(cd.sides[static_cast<int>(Shape::Mid)]);
        cd.A[static_cast<int>(Shape::EndA)] = area_linear(cd.sides[static_cast<int>(Shape::EndA)]);
        cd.A[static_cast<int>(Shape::EndB)] = area_linear(cd.sides[static_cast<int>(Shape::EndB)]);
        return cd;
    }
    const ChartData& get_chart(int e, int v, int c, std::array<std::optional<ChartData>, 4>& cache) const {
        auto& slot = cache[static_cast<size_t>(c)];
        if (!slot) slot = build_chart(e, v, c);
        return *slot;
    }
    static void ensure_derivatives(ChartData& cd) {
        if (cd.has_g) return;
        for (int k = 0; k < 3; ++k)
            cd.g[k] = trim(derivative(cd.A[k].N) * cd.A[k].D - cd.A[k].N * derivative(cd.A[k].D));
        cd.has_g = true;
    }
    // Which piece is active, from the signs of s and s - 1.
    static Shape shape_of(int s_sign, int s1_sign) {
        if (s_sign < 0) return Shape::EndA;
        if (s1_sign > 0) return Shape::EndB;
        return Shape::Mid;
    }
    // True if g has no root in [lo, hi] ([lo, +infinity) when hi is empty) at which Mid is active
    // on either side (issue #150); false when that cannot be proved. Mid is active where s >= 0
    // and s - 1 <= 0 (shape_of), and the shape is constant on each open piece between the real
    // roots of s.N, s.D and s1.N, which have degree at most 2. Those roots are enclosed in rational
    // intervals (overlapping ones merged) and the shape of each gap between enclosures is read at
    // a rational point inside it. g is then proved root-free by Descartes' rule (on balls first,
    // exactly if the balls cannot tell) on every enclosure and on every gap where Mid is active.
    // Any other root of g lies inside a piece of another shape, so the shape is not Mid just before
    // or after it, and the root loop would skip it. On the office plans this holds for about 85%
    // of the Mid derivatives (degree 6), whose exact roots were 10% of the run time.
    static bool mid_root_free(const ChartData& cd, const Poly& g, const Rational& lo, const std::optional<Rational>& hi) {
        if (lo < 0) return false;  // the enclosures below are of the roots t >= 0 only
        std::vector<std::pair<Rational, Rational>> encl;
        for (const Poly* q : {&cd.s.N, &cd.s.D, &cd.s1.N}) {
            if (q->size() < 2) continue;
            for (const auto& x : RealRoot::nonneg_real_roots(*q)) {
                if (x.is_rational()) encl.emplace_back(x.rational_value(), x.rational_value());
                else encl.emplace_back(rational_below(x), rational_above(x));
            }
        }
        std::sort(encl.begin(), encl.end());
        const BallRootFree ball(g);
        auto root_free = [&](const Rational& a, const std::optional<Rational>& b) { return ball(a, b) || no_root_in(g, a, b); };
        auto mid_at = [&](const Rational& m) {
            auto sg = [&](const Poly& q) { return q.empty() ? 0 : sgn(b_detail::eval_poly(q, m)); };
            return shape_of(sg(cd.s.N) * sg(cd.s.D), sg(cd.s1.N) * sg(cd.s1.D)) == Shape::Mid;
        };
        Rational pos = lo;  // [lo, pos] is done
        for (size_t i = 0; i < encl.size();) {
            Rational a = encl[i].first, b = encl[i].second;
            for (++i; i < encl.size() && encl[i].first <= b; ++i)
                if (encl[i].second > b) b = encl[i].second;
            if (b < lo) continue;
            if (hi && a > *hi) break;
            if (a > pos && mid_at(Rational((pos + a) / 2)) && !root_free(pos, a)) return false;
            if (a < lo) a = lo;
            if (hi && b > *hi) b = *hi;
            if (!root_free(a, b)) return false;
            if (b > pos) pos = b;
        }
        if (hi) return !(pos < *hi) || !mid_at(Rational((pos + *hi) / 2)) || root_free(pos, *hi);
        return !mid_at(Rational(pos + 1)) || root_free(pos, std::nullopt);
    }
    static int frac_sign_before(const Frac& f, const RealRoot& x) {
        return b_detail::sign_before(f.N, x) * b_detail::sign_before(f.D, x);
    }

    // Orientations in I (as absolute charts) at which a vertex w seen from x is aligned with x:
    // horizontally (on the top side's line through x = u) or vertically (on the right side's
    // line through x = v).
    static std::vector<std::pair<Angle, int>> alignments_in(const EventMap& M, const std::pair<Angle, Angle>& I,
                                                             int x, bool horizontal) {
        const prs::SimplePolygon& P = M.polygon();
        std::vector<std::pair<Angle, int>> out;
        for (int w = 0; w < P.size(); ++w) {
            if (w == x || !M.sees_vertex(x, w)) continue;
            for (int qq = I.first.q; qq <= I.second.q; ++qq) {
                const int c = chart(qq);
                const LocalLin X = local_lin(P.vertex(x), c), W = local_lin(P.vertex(w), c);
                for (const Angle& a : roots_in_quadrant(horizontal ? W.Y - X.Y : W.X - X.X, c)) {
                    const Angle at(qq, a.t);
                    if (I.first < at && at < I.second) out.emplace_back(at, w);
                }
            }
        }
        return out;
    }
    std::vector<std::pair<Angle, int>> alignments(int x, bool horizontal) const {
        return alignments_in(M_, top_->I, x, horizontal);
    }

    // Step 4 for the pair (e, v): ends where another vertex w reaches the top side (top) or the
    // right side (!top), at the alignment angle th.
    void contact_end(int e, int v, const Angle& th, int w, bool top, const ChartData& cd,
                     std::array<std::optional<ChartData>, 4>& cache) {
        if (w == u_ || w == v) return;
        const int c = chart(th.q);
        const bool pole = sign_at(cd.s.D, th.t) == 0;
        const LocalLin W = local_lin(P_.vertex(w), c);
        // The side where w is outside the rectangle: above the top line, right of the right
        // side's line. out is linear and vanishes at th.t, so its one-sided signs follow from out[1].
        const LocalLin X = local_lin(P_.vertex(top ? u_ : v), c);
        const Poly out = top ? trim(W.Y - X.Y) : trim(W.X - X.X);
        bool feasible_after, feasible_before;
        if (out.size() == 2) {
            const int slope = sgn(out[1]);
            feasible_after = slope > 0;
            feasible_before = slope < 0;
        } else {
            feasible_after = sign_after(out, th.t) > 0;
            feasible_before = b_detail::sign_before(out, th.t) > 0;
        }
        auto try_side = [&](Shape sh) {
            if (pole && sh == Shape::Mid) return;
            const Sides& r = cd.sides[static_cast<int>(sh)];
            for (const Frac* f : {&r.L, &r.B, &r.R, &r.T})
                if (sign_at(f->D, th.t) == 0) return;
            // w strictly inside the side (the sides' denominators are nonzero at th, above).
            if (top) {
                if (!(sign_poly_minus_frac(W.X, r.L, th.t) > 0 && sign_poly_minus_frac(W.X, r.R, th.t) < 0)) return;
            } else {
                if (!(sign_poly_minus_frac(W.Y, r.B, th.t) > 0 && sign_poly_minus_frac(W.Y, r.T, th.t) < 0)) return;
            }
            // In pruned mode, drop before check() if the exact piece area is strictly below floor.
            if (const RealRoot* floor = area_floor()) {
                if (frac_below(cd.A[static_cast<int>(sh)], th.t, *floor)) return;
            }
            check(e, v, th, true, cache, sh);
        };
        if (feasible_after) {
            const Shape after = shape_of(sign_after(cd.s, th.t), sign_after(cd.s1, th.t));
            if (sign_after(cd.g[static_cast<int>(after)], th.t) <= 0) try_side(after);
        }
        if (feasible_before) {
            const Shape before = shape_of(frac_sign_before(cd.s, th.t), frac_sign_before(cd.s1, th.t));
            if (b_detail::sign_before(cd.g[static_cast<int>(before)], th.t) >= 0) try_side(before);
        }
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
                if (top_->I.first < a && a < top_->I.second) at.push_back(a);
            }
        std::sort(at.begin(), at.end());
        at.erase(std::unique(at.begin(), at.end()), at.end());
        std::vector<CornerEvent> out;
        for (size_t i = 0; i < at.size(); ++i) {
            const Angle lo = i > 0 ? at[i - 1] : top_->I.first, hi = i + 1 < at.size() ? at[i + 1] : top_->I.second;
            out.push_back({at[i], corner_contained(v, angle_between(lo, at[i])), corner_contained(v, angle_between(at[i], hi))});
        }
        return out;
    }

    void run_pair(int e, int v, const std::vector<std::pair<Angle, int>>& right_ends,
                  const std::vector<CornerEvent>& corners, const std::vector<VecBound>* v_bounds) {
        ++stats_->pairs;
        std::array<std::optional<ChartData>, 4> cache;
        for (int qq = top_->I.first.q; qq <= top_->I.second.q; ++qq) {
            const int c = chart(qq);
            const bool first = qq == top_->I.first.q, last = qq == top_->I.second.q;
            const RealRoot lo = first ? top_->I.first.t : RealRoot(Rational(0));
            if (last && !(lo < top_->I.second.t)) continue;
            // O(1) chart-level geometric bound before polynomial construction (pruned mode).
            if (has_floor_bound_ && v_bounds) {
                const int e2 = P_.next(e);
                const double w2_ub = std::max(chart_proj_x_sq_ub((*v_bounds)[static_cast<size_t>(e)], c),
                                              chart_proj_x_sq_ub((*v_bounds)[static_cast<size_t>(e2)], c));
                const double h2_ub = std::max(chart_proj_y_sq_ub(top_->u_bounds[static_cast<size_t>(e)], c),
                                              chart_proj_y_sq_ub(top_->u_bounds[static_cast<size_t>(e2)], c));
                const double prod_ub = mul_up(w2_ub, h2_ub);
                if (std::isfinite(prod_ub) && prod_ub < floor_sq_lb_) continue;
            }
            auto& slot = cache[static_cast<size_t>(c)];
            if (!slot) slot = build_chart(e, v, c);
            ChartData& cd = *slot;
            // Pruned mode (largest(), area_bounds.hpp): every candidate here has the area of one
            // of the three shapes, so the chart is skipped if all three are bounded below the floor.
            if (const RealRoot* floor = area_floor()) {
                Rational lo_q = rational_below(lo);
                if (lo_q < 0) lo_q = 0;
                const std::optional<Rational> hi_q = last ? std::optional<Rational>(rational_above(top_->I.second.t)) : std::nullopt;
                const double fl = has_floor_bound_ ? floor_lb_ : lower_double(*floor);
                bool below = true;
                for (int k = 0; k < 3 && below; ++k) {
                    const auto ub = area_upper_bound(cd.A[k].N, cd.A[k].D, lo_q, hi_q);
                    below = ub && *ub < fl;
                }
                if (below) continue;
            }
            ensure_derivatives(cd);
            const Frac& s = cd.s;
            const Frac& s1 = cd.s1;
            std::set<RealRoot> seen;
            // Only roots in I are used: a shape whose derivative provably has none in a closed
            // rational interval around I's part in this chart skips root isolation (issue #150).
            const Rational root_lo = lo.is_rational() ? lo.rational_value() : rational_below(lo);
            const std::optional<Rational> root_hi =
                last ? std::optional<Rational>(rational_above(top_->I.second.t)) : std::nullopt;
            for (int k = 0; k < 3; ++k) {
                if (cd.g[k].size() < 2) continue;
                if (no_root_in(cd.g[k], root_lo, root_hi)) {
                    ++stats_->root_skips;
                    continue;
                }
                // The Mid derivative (degree 6, exact roots costly): skip it when it has no root
                // where Mid is active, as every root it has would be skipped as inactive below.
                if (k == static_cast<int>(Shape::Mid) && cd.g[k].size() > 3 &&
                    mid_region_skip().load(std::memory_order_relaxed) && mid_root_free(cd, cd.g[k], root_lo, root_hi)) {
                    ++stats_->mid_skips;
                    continue;
                }
                // lo >= 0 (chart parameters are nonnegative), so a negative root never passes the
                // interval test below: ask only for the roots t >= 0 (same roots, same order). On
                // the office plans about half the stationary roots were negative.
                for (const auto& x : RealRoot::nonneg_real_roots(cd.g[k])) {
                    if (first ? !(x > lo) : !(x >= lo)) continue;  // the open interval I
                    if (last && !(x < top_->I.second.t)) continue;
                    if (sign_at(s.D, x) == 0) continue;  // p or q undefined: no rectangle
                    const Shape before = shape_of(frac_sign_before(s, x), frac_sign_before(s1, x));
                    const Shape after = shape_of(sign_after(s, x), sign_after(s1, x));
                    if (static_cast<int>(before) != k && static_cast<int>(after) != k) continue;
                    // Only a root processed for an active shape counts as seen: an inactive
                    // shape's root at the same angle must not hide it (review 3).
                    if (!seen.insert(x).second) continue;
                    if (!(b_detail::sign_before(cd.g[static_cast<int>(before)], x) > 0 &&
                          sign_after(cd.g[static_cast<int>(after)], x) < 0))
                        continue;
                    ++stats_->theta_z;
                    candidate(e, v, Angle(qq, x), cache);
                }
            }
            // The ends of I as theta_Z (issue #44, #83): where the area does not decrease towards
            // an end of I, the largest rectangle of the pair on that side is at I's end. When the
            // top-right corner is contained at I's end, check that endpoint directly (covering
            // double flush-edge B3 optima where both top and right contacts are at ends of I);
            // otherwise binary-search for the nearest corner end inside I.
            auto end_of_I = [&](const RealRoot& t, bool at_start) {
                const Shape k = at_start ? shape_of(sign_after(s, t), sign_after(s1, t))
                                         : shape_of(frac_sign_before(s, t), frac_sign_before(s1, t));
                if (k == Shape::Mid && sign_at(s.D, t) == 0) return;
                const Poly& gk = cd.g[static_cast<int>(k)];
                const bool grows = at_start ? sign_after(gk, t) <= 0 : b_detail::sign_before(gk, t) >= 0;
                if (!grows) return;
                const Angle th(qq, t);
                if (corner_contained(v, th)) {
                    check(e, v, th, true, cache, k);
                    return;
                }
                ++stats_->theta_z;
                candidate(e, v, th, cache);
            };
            if (first) end_of_I(lo, true);
            if (last) end_of_I(top_->I.second.t, false);
            // Every corner end (issue #45): where the corner's containment changes and the area
            // falls into the side where the corner is contained, the end is a candidate, even
            // when a local minimum lies between it and the nearest theta_Z (the paper takes the
            // corner ends nearest each theta_Z only).
            for (const CornerEvent& ce : corners) {
                if (ce.th.q != qq || ce.before == ce.after) continue;
                const Shape k = ce.after ? shape_of(sign_after(s, ce.th.t), sign_after(s1, ce.th.t))
                                         : shape_of(frac_sign_before(s, ce.th.t), frac_sign_before(s1, ce.th.t));
                if (k == Shape::Mid && sign_at(s.D, ce.th.t) == 0) continue;
                const bool falls = ce.after ? sign_after(cd.g[static_cast<int>(k)], ce.th.t) <= 0
                                            : b_detail::sign_before(cd.g[static_cast<int>(k)], ce.th.t) >= 0;
                if (falls) check(e, v, ce.th, true, cache, k);
            }
            for (const auto& [a, w] : top_->top_ends)
                if (a.q == qq) contact_end(e, v, a, w, true, cd, cache);
            for (const auto& [a, w] : right_ends)
                if (a.q == qq) contact_end(e, v, a, w, false, cd, cache);
        }
    }

    // Step 2 for one theta_Z.
    void candidate(int e, int v, const Angle& th, std::array<std::optional<ChartData>, 4>& cache) {
        if (corner_contained(v, th)) {
            check(e, v, th, false, cache);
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
            if (top_->I.first < a && a < top_->I.second) check(e, v, a, true, cache);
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
    // Whether the ray from vertex w towards b (a is w's position) reaches b, by a walk in 64-bit
    // balls (issue #160): -1 certainly not, +1 certainly, 0 undecided. When every side test
    // along the walk is decided, it visits the same triangles as the exact walk and its hit
    // parameter encloses the exact t*, so a ball t* - 1 < 0 proves the shot stops short and
    // t* - 1 > 0 that it passes b. Any ambiguous sign, and t* = 1 (b on the boundary, which a
    // ball cannot prove), give 0 and the exact walk decides. On g2-mild-n32-s0, 3,579 of 5,758
    // vertex shots stopped short, and 2,021 passed their corner; 158 ended exactly at it.
    int arb_reach(int w, const std::pair<FieldValue, FieldValue>& a, const std::pair<FieldValue, FieldValue>& b) const {
        const prs::SimplePolygon& Q = top_->FR.ray_shooter().polygon();
        const int n = Q.size();
        const int v = Q.reversed() ? n - 1 - w : w;  // as FieldRayShooter::stored_vertex
        const prs::Point& p = Q.vertex(v);
        try {
            const ArbFilterFT dx = ArbFilterFT(b.first.ball()) - ArbFilterFT(a.first.ball());
            const ArbFilterFT dy = ArbFilterFT(b.second.ball()) - ArbFilterFT(a.second.ball());
            if (sgn(dx) == 0 && sgn(dy) == 0) return 0;
            const auto h = top_->walker_arb.from_vertex(v, ArbFilterFT(p.x), ArbFilterFT(p.y), dx, dy);
            const ArbFilterFT diff = h.t_num - h.t_den;
            if (arb_is_negative(diff.v)) return -1;
            if (arb_is_positive(diff.v)) return 1;
            return 0;
        } catch (const ArbAmbiguous&) {
            return 0;
        }
    }
    bool reaches_from_vertex(int w, const std::pair<FieldValue, FieldValue>& a,
                             const std::pair<FieldValue, FieldValue>& b) const {
        const int ball = arb_reach(w, a, b);
        if (ball != 0) {
            ++(ball < 0 ? stats_->arb_misses : stats_->arb_reaches);
            if (!cross_check_arb().load(std::memory_order_relaxed)) return ball > 0;
        }
        const auto h = top_->FR.shoot_from_vertex(w, b.first - a.first, b.second - a.second);
        count_shot(h.faces_visited);
        const bool ok = h.reaches(FieldValue(1));
        if (ball != 0 && ok != (ball > 0)) ++stats_->arb_disagreements;
        return ok;
    }
    bool reaches_from_edge(int e, const std::pair<FieldValue, FieldValue>& a,
                           const std::pair<FieldValue, FieldValue>& b) const {
        const auto h = top_->FR.shoot_from_edge(e, a.first, a.second, b.first - a.first, b.second - a.second);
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
    void check(int e, int v, const Angle& th, bool endpoint, std::array<std::optional<ChartData>, 4>& cache,
               std::optional<Shape> forced = std::nullopt) {
        ++stats_->checks;
        const int c = chart(th.q);
        const ChartData& cd = get_chart(e, v, c, cache);
        Shape S;
        if (forced) {
            S = *forced;
        } else {
            if (sign_at(cd.s.D, th.t) == 0) return;
            const FieldValue sv = value_at(cd.s, th.t);
            S = shape_of(sgn(sv), sgn(sv - FieldValue(1)));
        }
        const Sides& r = cd.sides[static_cast<int>(S)];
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
        const FieldValue a = (R - L) * (T - B) / at.s;
        if (const RealRoot* floor = area_floor(); floor && a.below(*floor)) return;
        const auto TL = at.world(L, T), TR = at.world(R, T), BL = at.world(L, B), BR = at.world(R, B);
        const auto Uw = at.vertex(u_), Vw = at.vertex(v);
        const bool ok = reaches_from_vertex(u_, Uw, TR) && reaches_from_vertex(u_, Uw, TL) &&
                        reaches_from_vertex(v, Vw, TR) && reaches_from_vertex(v, Vw, BR) &&
                        (w >= 0 ? reaches_from_vertex(w, BL, BR) && reaches_from_vertex(w, BL, TL)
                                : reaches_from_edge(e, BL, BR) && reaches_from_edge(e, BL, TL));
        if (!ok) return;
        out_.push_back({u_, w >= 0 ? -1 : e, v, w, th, a.to_root(), endpoint, {L, B, R, T}});
    }

    const EventMap& M_;
    const prs::SimplePolygon& P_;
    int u_;
    std::unique_ptr<Top> own_top_;  // set by the per-u constructor only
    const Top* top_ = nullptr;
    bool has_floor_bound_ = false;
    double floor_lb_ = 0.0;
    double floor_sq_lb_ = 0.0;
    Stats own_;
    Stats* stats_;
    const std::vector<char>* reached_e_ = nullptr;  // nullptr: every edge
    std::vector<LocalMaxB3> out_;
};

}  // namespace choi
