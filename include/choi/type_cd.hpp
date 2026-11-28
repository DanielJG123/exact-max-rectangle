// Locally maximal rectangles of types C and D (Section 5) with u as the top side contact, read
// from the double staircase of u (spec/03 3.12).
//
// Type C: corner contacts at the top-right corner, on the edge e holding lambda-bar(u) (the
// foot of u's rightward ray), and at the bottom-left corner c, on S_theta(u):
// - C1: c at the midpoint of pq on an oblique segment of S_theta(u) (p, q: the line of the
//   oblique edge e' with the top line and with the right side; as for B3, the paper's
//   "midpoint of p = l cap eta(lambda-bar(u)) and q = l cap delta(lambda-bar(u))"), or on an
//   extremal vertex of S_theta(u) (the closest point of the segment when the midpoint is off
//   it, at a vertex);
// - C2: another side contact p on the left: c = delta-bar(p), the upper end of the oblique
//   segment of the type (B) step (p, b');
// - C3: another side contact on the bottom: q left of u, the lower end of a type (B) step with
//   oblique edge e', c = eta-bar(q); or v right of u, the lower end of the last step
//   (v, lambda-bar(u)) of S_{theta+pi/2}(u), c on the oblique segment of S_theta(u) at v's
//   height (as B2's g(q) case).
// The right half is feasible when S_{theta+pi/2}(u) at c's height is in its last step and
// (lambda-bar_x, c_y) is not cut by that step's oblique edge. The mirror placement (corner
// contacts at the top-left and bottom-right) is found on the mirror image of P.
//
// Type D: corner contacts at both top corners, on the edges e' and e holding eta-bar(u) and
// lambda-bar(u); the rectangle spans [eta-bar_x, lambda-bar_x] below u. Only the first step of
// S_theta(u) and the last of S_{theta+pi/2}(u) matter:
// - D1: a bottom corner on the oblique edge of one of them (bottom-left on the first step's,
//   bottom-right on the last step's);
// - D2: a side contact on the bottom: the first tip of S_theta(u), or the lower end of the last
//   step of S_{theta+pi/2}(u).
// D is its own mirror image.
//
// Incremental by default, with a mode that recomputes between consecutive events.
#pragma once

#include "choi/containment.hpp"
#include "choi/families.hpp"

namespace choi {

namespace cd_detail {
enum Id { C1 = 31, C2 = 32, C3 = 33, D1 = 41, D2 = 42 };

// One-sided feasibility at an interval end (issues #9 and review 3, spec/03 3.29, 3.31). The
// families' intervals are where they are possibly feasible, and containment is checked at
// the candidate itself. At an end (a ray event, say) the rectangle can be contained while
// the family is infeasible just inside its interval: it is then the limit of a neighbouring
// family, not a maximum of its own. So containment is also decided just inside the
// interval, exactly:
// - Containment of the family's rectangle can change only at a root of one of these
//   rational functions of t: a vertex of P on the line of a side (x_w - L, x_w - R,
//   y_w - B, y_w - T), a corner on the line of an edge of P (the cross product), or a pole
//   of a side. Between two consecutive roots it is constant.
// - So the nearest root r on the interval's side of t0 is found, and the four sides of the
//   rectangle at a rational strictly between t0 and r are tested with exact segment
//   containment (segment_inside; P is simple, so a rectangle whose boundary lies in P lies
//   in P). The chart's parametrisation extends past t = 0, so an end at a chart's start is
//   sampled at a negative t, with the same formulas.
// This replaces a test of the touching contacts alone, which missed a reflex vertex's edges
// cutting into the rectangle while the vertex moved out (review 3).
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
inline bool feasible_inside(const prs::SimplePolygon& P_, const LocalMaxF& m, const prs::RayShooter& rays) {
    if (!m.endpoint || m.side == 0) return true;
    const RealRoot& t0 = m.th.t;
    const int c = m.th.quadrant();
    const auto& [Lf, Bf, Rf, Tf] = m.sides;
    const int n = P_.size();
    std::vector<Poly> events;
    for (const Frac* f : {&Lf, &Bf, &Rf, &Tf}) events.push_back(f->D);
    for (int w = 0; w < n; ++w) {
        const LocalLin V = local_lin(P_.vertex(w), c);
        for (const Frac* f : {&Lf, &Rf}) events.push_back(V.X * f->D - f->N);
        for (const Frac* f : {&Bf, &Tf}) events.push_back(V.Y * f->D - f->N);
    }
    const std::array<std::pair<const Frac*, const Frac*>, 4> corner{{{&Lf, &Tf}, {&Rf, &Tf}, {&Rf, &Bf}, {&Lf, &Bf}}};
    for (int e = 0; e < n; ++e) {
        const LocalLin E1 = local_lin(P_.vertex(e), c), E2 = local_lin(P_.vertex(P_.next(e)), c);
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
            if (m.side > 0 ? !(r > t0) : !(r < t0)) continue;
            if (!near || (m.side > 0 ? r < *near : r > *near)) near = r;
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
        return m.side > 0 ? (near ? rational_between(t0, *near) : t0_above) : (near ? rational_between(*near, t0) : t0_below);
    };
    Rational ts = sample();
    for (const Poly& p : others) {
        for (int halvings = 0;; ++halvings) {
            // The closed window from t0 to ts, widened to rationals around t0: tight ones (a
            // unit off, as t0_below and t0_above are, the window would hold most polynomials'
            // other roots, and every check would fall through to an exact isolation).
            const Rational lo = m.side > 0 ? t0_lo : ts, hi = m.side > 0 ? ts : t0_hi;
            if (root_free(p, lo, hi)) break;
            if (halvings == 24) {  // inconclusive: isolate exactly and move the window's end
                nearest(p, near);
                // Only ever towards t0: the polynomials before p were cleared up to ts.
                const Rational t1 = sample();
                if (m.side > 0 ? t1 < ts : t1 > ts) ts = t1;
                break;
            }
            ts = m.side > 0 ? rational_between(t0, RealRoot(ts)) : rational_between(RealRoot(ts), t0);
        }
    }
    // An explicit Rational: an auto return would be a gmpxx expression over temporaries.
    auto at = [&](const Frac& f) -> Rational { return b_detail::eval_poly(f.N, ts) / b_detail::eval_poly(f.D, ts); };
    const Rational L = at(Lf), B = at(Bf), R = at(Rf), T = at(Tf);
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
}

class TypeC {
   public:
    TypeC(const EventMap& M, int u, bool recompute = false, SweepStats* stats = nullptr,
          RectangleContainment::Stats* containment_stats = nullptr)
        : P_(M.polygon()), u_(u), E_(std::in_place, M, u, [this](const DoubleStaircase& ds, const Angle& s, std::vector<Family>& out) {
              generate(ds, s, out);
          }, [this](const DoubleStaircase& ds, const Angle& s, FamilyChanges& changes) {
              update(ds, s, changes);
          }, recompute, stats) {
        // The paper's check of each candidate (Lemmas 15 and 16): Gamma_theta(Z) in P, O(log n).
        const RectangleContainment C(M.ray_shooter());
        for (const auto& m : E_->maxima())
            if (contained(C, M.ray_shooter(), m, containment_stats)) out_.push_back(m);
    }
    // For a shared rotation (FamilyEngine::run_shared): no engine of its own; generator() and
    // updater() for the shared run, and accept() for its maxima.
    TypeC(const prs::SimplePolygon& P, int u, DeferredFamilies) : P_(P), u_(u) {}
    FamilyEngine::Generator generator() {
        return [this](const DoubleStaircase& ds, const Angle& s, std::vector<Family>& out) { generate(ds, s, out); };
    }
    FamilyEngine::Updater updater() {
        return [this](const DoubleStaircase& ds, const Angle& s, FamilyChanges& changes) { update(ds, s, changes); };
    }
    // The shared run's maxima for C, after the paper's containment check.
    std::vector<LocalMaxF> accept(const EventMap& M, const std::vector<LocalMaxF>& ms) const {
        const RectangleContainment C(M.ray_shooter());
        std::vector<LocalMaxF> out;
        for (const auto& m : ms)
            if (contained(C, M.ray_shooter(), m, nullptr)) out.push_back(m);
        return out;
    }
    const std::vector<LocalMaxF>& maxima() const { return out_; }

   private:
    // Top side through u, the top-right corner lambda-bar(u) on e = id[3], the bottom-left
    // corner on the oblique edge id[2], or on the vertex id[1] (C1 with the corner on a vertex).
    bool contained(const RectangleContainment& C, const prs::RayShooter& rays, const LocalMaxF& m,
                   RectangleContainment::Stats* stats) const {
        const auto& [L, B, R, T] = m.box;
        const int c = m.th.quadrant();
        const LocalLin U = local_lin(P_.vertex(u_), c);
        const RectangleContainment::Source top{true, u_, {value_at(U.X, m.th.t), value_at(U.Y, m.th.t)}};
        const RectangleContainment::Source right{false, m.id[3], {R, T}};
        const bool on_vertex = m.id[2] < 0;
        const RectangleContainment::Source corner{on_vertex, on_vertex ? m.id[1] : m.id[2], {L, B}};
        return C.contains(m.th, L, B, R, T, top, right, corner, corner, stats) && cd_detail::feasible_inside(P_, m, rays);
    }


    void generate(const DoubleStaircase& ds, const Angle& s, std::vector<Family>& out, FamilyChanges* changes = nullptr) const {
        const auto steps = ds.low().steps();
        if (changes && changes->stats) {
            changes->full_low_scan = true;
            changes->scanned_steps += steps.size();
        }
        std::vector<int> vertices;
        for (const Step& step : steps)
            if (step.b >= 0) vertices.push_back(step.b);
        generate_selected(ds, s, steps, vertices, true, out);
        foot_edge_ = ds.right().down_edge();
    }

    // The families of C. Their conditions are those of the bottom-left corner on S_theta(u)
    // only. The right half (the bottom-right corner and the right side below lambda-bar(u))
    // is not a condition: following the paper, the interval of a family is the one where it
    // is possibly feasible, and each candidate is checked for containment (`contained`).
    // So the families depend on the last step of S_{theta+pi/2}(u) only through the edge e
    // holding lambda-bar(u), except C3 with its bottom contact v the lower end of that step.
    void generate_selected(const DoubleStaircase& ds, const Angle& s, const std::vector<Step>& steps,
                           const std::vector<int>& vertices, bool include_right, std::vector<Family>& out) const {
        const Charts H{P_};
        const int u = u_;
        const int e = ds.right().down_edge();          // holds lambda-bar(u)
        const int le = ds.low().left_edge(), de = ds.low().down_edge();
        const Step rl = ds.right().step_ending_at(Step::down_foot).value();
        const int ra = rl.a, ro = rl.oblique;
        auto rect_with_corner = [H, u, e](std::function<std::pair<Frac, Frac>(int)> corner) {
            return [H, u, e, corner](int c) {
                const Frac T = H.Y(u, c), R = H.x_on(e, c, T);
                const auto [cx, cy] = corner(c);
                return std::array<Frac, 4>{cx, cy, R, T};
            };
        };
        auto reflex = [&](int w) { return w >= 0 && P_.is_reflex(w); };
        const auto foot = last_step_anchor(StaircaseSide::Right);  // invalidated at ray events only
        for (const Step& ls : steps) {
            if (ls.oblique < 0) continue;
            const int ep = ls.oblique, up = ls.a, lo = ls.b;
            auto up_x = [H, u, up, le](int c) { return up >= 0 ? H.X(up, c) : H.x_on(le, c, H.Y(u, c)); };
            auto low_y = [H, u, lo, de](int c) { return lo >= 0 ? H.Y(lo, c) : H.y_on(de, c, H.X(u, c)); };
            {  // C1: the midpoint.
                auto corner = [H, u, e, ep](int c) {
                    const Frac T = H.Y(u, c), R = H.x_on(e, c, T);
                    return std::make_pair(Charts::mid(H.x_on(ep, c, T), R), Charts::mid(T, H.y_on(ep, c, R)));
                };
                Family f;
                f.id = {cd_detail::C1, -1, ep, e};
                f.anchors = {step_anchor(StaircaseSide::Low, ls), foot};
                f.rect = rect_with_corner(corner);
                f.conditions = [corner, up_x, low_y](int c) {
                    const auto [cx, cy] = corner(c);
                    return std::vector<Poly>{Charts::ge(cx, up_x(c)), Charts::ge(cy, low_y(c))};
                };
                out.push_back(f);
            }
            if (reflex(up) && ep != up) {  // C2: the left contact p = up, corner delta-bar(p)
                auto corner = [H, up, ep](int c) { return std::make_pair(H.X(up, c), H.y_on(ep, c, H.X(up, c))); };
                Family f;
                f.id = {cd_detail::C2, up, ep, e};
                f.anchors = {step_anchor(StaircaseSide::Low, ls), foot};
                f.rect = rect_with_corner(corner);
                f.conditions = [](int) { return std::vector<Poly>{}; };
                out.push_back(f);
            }
            if (reflex(lo) && ep != P_.prev(lo)) {  // C3: the bottom contact q = lo, corner eta-bar(q)
                auto corner = [H, lo, ep](int c) { return std::make_pair(H.x_on(ep, c, H.Y(lo, c)), H.Y(lo, c)); };
                Family f;
                f.id = {cd_detail::C3, lo, ep, e};
                f.anchors = {step_anchor(StaircaseSide::Low, ls), foot};
                f.rect = rect_with_corner(corner);
                f.conditions = [](int) { return std::vector<Poly>{}; };
                out.push_back(f);
            }
        }
        for (int w : vertices) {  // C1 with the corner on an extremal vertex
            auto corner = [H, w](int c) { return std::make_pair(H.X(w, c), H.Y(w, c)); };
            Family f;
            f.id = {cd_detail::C1, w, -1, e};
            f.anchors = {vertex_anchor(StaircaseSide::Low, w), foot};
            f.rect = rect_with_corner(corner);
            f.conditions = [](int) { return std::vector<Poly>{}; };
            out.push_back(f);
        }
        // C3 with the bottom contact v right of u: the last step (v, lambda-bar(u)) of type (A),
        // and S_theta(u) on an oblique segment at v's height.
        if (include_right && reflex(ra) && ro < 0) {
            const int v = ra;
            const auto ls = ds.low().step_at_height(local_at(P_.vertex(v), s).y, &s);
            if (ls && ls->oblique >= 0) {
                const int ep = ls->oblique, up = ls->a;
                auto corner = [H, v, ep](int c) { return std::make_pair(H.x_on(ep, c, H.Y(v, c)), H.Y(v, c)); };
                auto up_x = [H, u, up, le](int c) { return up >= 0 ? H.X(up, c) : H.x_on(le, c, H.Y(u, c)); };
                Family f;
                f.id = {cd_detail::C3, v, ep, e};
                f.anchors = {vertex_anchor(StaircaseSide::Right, v), foot};
                f.rect = rect_with_corner(corner);
                f.conditions = [corner, up_x](int c) { return std::vector<Poly>{Charts::ge(corner(c).first, up_x(c))}; };
                out.push_back(f);
            }
        }
    }

    void update(const DoubleStaircase& ds, const Angle& s, FamilyChanges& changes) const {
        const size_t start = changes.families.size();
        // A ray event (lambda-bar(u) moves to another edge): every family's top-right corner
        // changes, O(n) at each of O(n) ray events (the paper's case (2)).
        if (ds.right().down_edge() != foot_edge_) {
            changes.invalidated.push_back(last_step_anchor(StaircaseSide::Right));
            generate(ds, s, changes.families, &changes);
            changes.count_generated(RightStep, start);
            return;
        }
        // Another change of the last step (lambda-bar(u), v) (the paper's case (3)): only C3
        // with the bottom contact v depends on it, O(1).
        bool right_done = false;
        if (any_step_changed(ds.right(), [](const Step& st) { return st.b == Step::down_foot; })) {
            for (const Step& st : ds.right().removed_steps())
                if (st.b == Step::down_foot && st.a >= 0) changes.invalidated.push_back(vertex_anchor(StaircaseSide::Right, st.a));
            if (const auto rl = ds.right().step_ending_at(Step::down_foot); rl && rl->a >= 0)
                changes.invalidated.push_back(vertex_anchor(StaircaseSide::Right, rl->a));
            generate_selected(ds, s, {}, {}, true, changes.families);
            changes.count_generated(RightStep, start);
            right_done = true;
        }
        const size_t after_right = changes.families.size();

        const StaircaseChanges low(ds.low());
        std::vector<Step> steps;
        std::vector<int> vertices;
        for (int a : low.step_starts) {
            changes.invalidated.push_back({StaircaseSide::Low, FamilyAnchor::Kind::Step, a});
            if (auto step = ds.low().step_starting_at(a); step && step->oblique >= 0) steps.push_back(*step);
        }
        for (const auto& [w, change] : low.vertex_changes) {
            if (change == 0) continue;
            changes.invalidated.push_back(vertex_anchor(StaircaseSide::Low, w));
            if (change > 0) vertices.push_back(w);
        }

        const Step rl = ds.right().step_ending_at(Step::down_foot).value();
        bool low_at_contact = false, pair_at_contact = false;
        if (!right_done && rl.a >= 0 && P_.is_reflex(rl.a) && rl.oblique < 0) {
            const auto y = local_at(P_.vertex(rl.a), s).y;
            low_at_contact = any_step_changed(ds.low(), [&](const Step& st) {
                const auto a = ds.low().position_at(st.a, s).y;
                const auto b = ds.low().position_at(st.b, s).y;
                return (b <= y && y <= a) || (a <= y && y <= b);
            });
            for (const auto& [a, b] : ds.popped_pairs())
                if ((a == rl.a && ds.low().is_extremal(b)) || (b == rl.a && ds.low().is_extremal(a)))
                    pair_at_contact = true;
            if (low_at_contact || pair_at_contact)
                changes.invalidated.push_back(vertex_anchor(StaircaseSide::Right, rl.a));
        }

        const bool refresh_right = low_at_contact || pair_at_contact;
        if (!steps.empty() || !vertices.empty() || refresh_right)
            generate_selected(ds, s, steps, vertices, refresh_right, changes.families);
        if (changes.stats)
            for (size_t i = after_right; i < changes.families.size(); ++i) {
                const bool right_contact = changes.families[i].anchors.front().side == StaircaseSide::Right;
                if (!right_contact || low_at_contact) ++changes.stats->updates[LowStep];
                if (right_contact && pair_at_contact) ++changes.stats->updates[PoppedPair];
            }
    }

    const prs::SimplePolygon& P_;
    int u_;
    mutable int foot_edge_ = -1;  // the edge holding lambda-bar(u) at the last full generation
    std::optional<FamilyEngine> E_;  // empty for a type constructed with DeferredFamilies
    std::vector<LocalMaxF> out_;
};

class TypeD {
   public:
    TypeD(const prs::SimplePolygon& P, int u, DeferredFamilies) : P_(P), u_(u) {}
    TypeD(const EventMap& M, int u, bool recompute = false, SweepStats* stats = nullptr)
        : P_(M.polygon()), u_(u), E_(std::in_place, M, u, [this](const DoubleStaircase& ds, const Angle&, std::vector<Family>& out) {
              generate(ds, out);
          }, [this](const DoubleStaircase& ds, const Angle&, FamilyChanges& changes) {
              update(ds, changes);
          }, recompute, stats) {}
    const std::vector<LocalMaxF>& maxima() const {
        static const std::vector<LocalMaxF> none;
        return E_ ? E_->maxima() : none;
    }
    // For a shared rotation (FamilyEngine::run_shared): no engine of its own.
    FamilyEngine::Generator generator() {
        return [this](const DoubleStaircase& ds, const Angle&, std::vector<Family>& out) { generate(ds, out); };
    }
    FamilyEngine::Updater updater() {
        return [this](const DoubleStaircase& ds, const Angle&, FamilyChanges& changes) { update(ds, changes); };
    }

   private:
    void generate(const DoubleStaircase& ds, std::vector<Family>& out) const {
        const Charts H{P_};
        const int u = u_;
        const int le = ds.low().left_edge(), re = ds.right().down_edge(), de = ds.low().down_edge(), rle = ds.right().left_edge();
        const Step fl = ds.low().step_starting_at(Step::left_foot).value();
        const Step rl = ds.right().step_ending_at(Step::down_foot).value();
        const int fb = fl.b, fo = fl.oblique, ra = rl.a, ro = rl.oblique;
        auto L = [H, u, le](int c) { return H.x_on(le, c, H.Y(u, c)); };
        auto R = [H, u, re](int c) { return H.x_on(re, c, H.Y(u, c)); };
        // (eta-bar_x, y) in S_theta(u)'s region: the first step holds y, not cut.
        auto left_ok = [H, u, fb, fo, de, L](int c, const Frac& y) {
            std::vector<Poly> g{Charts::ge(y, fb >= 0 ? H.Y(fb, c) : H.y_on(de, c, H.X(u, c)))};
            if (fo >= 0) g.push_back(H.side(fo, c, L(c), y));
            return g;
        };
        auto right_ok = [H, u, ra, ro, rle, R](int c, const Frac& y) {
            std::vector<Poly> g{Charts::ge(y, ra >= 0 ? H.Y(ra, c) : H.y_on(rle, c, H.X(u, c)))};
            if (ro >= 0) g.push_back(H.side(ro, c, R(c), y));
            return g;
        };
        auto family = [&](std::vector<int> id, std::function<Frac(int)> bottom, std::function<std::vector<Poly>(int)> cond) {
            Family f;
            f.id = std::move(id);
            f.anchors = {step_anchor(StaircaseSide::Low, fl), last_step_anchor(StaircaseSide::Right)};
            f.rect = [H, u, L, R, bottom](int c) { return std::array<Frac, 4>{L(c), bottom(c), R(c), H.Y(u, c)}; };
            f.conditions = std::move(cond);
            out.push_back(f);
        };
        auto reflex = [&](int w) { return w >= 0 && P_.is_reflex(w); };
        // (An oblique edge holding the foot itself would put the corner at u's height.)
        if (fo >= 0 && fo != le) {  // D1, bottom-left corner on the first step's oblique edge
            auto y = [H, fo, L](int c) { return H.y_on(fo, c, L(c)); };
            family({cd_detail::D1, 0, le, re, fo}, y, [y, right_ok](int c) { return right_ok(c, y(c)); });
        }
        if (ro >= 0 && ro != re) {  // D1, bottom-right corner on the last step's oblique edge
            auto y = [H, ro, R](int c) { return H.y_on(ro, c, R(c)); };
            family({cd_detail::D1, 1, le, re, ro}, y, [y, left_ok](int c) { return left_ok(c, y(c)); });
        }
        if (reflex(fb) && fo < 0) {  // D2, the first tip on the bottom
            auto y = [H, fb](int c) { return H.Y(fb, c); };
            family({cd_detail::D2, fb, le, re}, y, [y, right_ok](int c) { return right_ok(c, y(c)); });
        }
        if (reflex(ra) && ro < 0) {  // D2, the lower end of the last step of S_{theta+pi/2}(u)
            auto y = [H, ra](int c) { return H.Y(ra, c); };
            family({cd_detail::D2, ra, le, re}, y, [y, left_ok](int c) { return left_ok(c, y(c)); });
        }
    }

    void update(const DoubleStaircase& ds, FamilyChanges& changes) const {
        if (any_step_changed(ds.low(), [](const Step& st) { return st.a == Step::left_foot; }))
            changes.invalidated.push_back({StaircaseSide::Low, FamilyAnchor::Kind::Step, Step::left_foot});
        if (any_step_changed(ds.right(), [](const Step& st) { return st.b == Step::down_foot; }))
            changes.invalidated.push_back(last_step_anchor(StaircaseSide::Right));
        if (!changes.invalidated.empty()) {
            const size_t start = changes.families.size();
            generate(ds, changes.families);
            for (const auto& anchor : changes.invalidated)
                changes.count_generated(anchor.side == StaircaseSide::Low ? LowStep : RightStep, start);
        }
    }

    const prs::SimplePolygon& P_;
    int u_;
    std::optional<FamilyEngine> E_;  // empty for a type constructed with DeferredFamilies
};

// Type E (Section 6): u the top side contact, the bottom-left corner on an oblique edge e_l of
// S_theta(u) and the bottom-right corner on an oblique edge e_r of S_{theta+pi/2}(u), joined
// by the bottom side at height B (spec/03 3.13):
// - E1: B maximises (T - B)(x_r(B) - x_l(B)), a quadratic in B (Fig. 9(a)); it is a maximum
//   when the width grows upwards (k = dx_r/dy - dx_l/dy > 0: the second derivative is -2k).
//   When the optimum is off the segments, a corner is at a vertex: a corner on an extremal
//   vertex of either staircase.
// - E2: another side contact: p on the left (B at delta-bar(p) on e_l), or v on the right (B
//   at the point of e_r below v).
// - E3: another corner contact at a top corner: the left side through eta-bar(u) with e_l the
//   oblique edge of the first step of S_theta(u), or the mirror case at lambda-bar(u).
// E is its own mirror image.
//
// Families by edge (issue #2, spec/03 3.34). As in the paper (Lemmas 17 and 18) and as for C
// (3.20), a family's interval is one where it is possibly feasible, and every candidate is
// checked for containment exactly (`contained`, O(log n)). A family's conditions do not refer
// to staircase steps: each corner lies on its edge (between the edge's endpoints), and E1's
// k > 0. So a family depends only on its edges, contacts and feet, and its anchors are those
// (FamilyAnchor::Kind::Edge, StepFrom, StepTo, Vertex, FootEdge): a step change that keeps
// the oblique edge (a shift, or a change of the step's other end) keeps every family on it,
// where step anchors re-paired all k of them. An interval end where a corner leaves its
// staircase segment (at a vertex) is no longer reported: the rectangle there has an extra
// contact, a breaking configuration of another family (E2, or E1 with a corner on a vertex)
// or type, a hand-over as for C.
class TypeE {
   public:
    TypeE(const prs::SimplePolygon& P, int u, DeferredFamilies) : P_(P), u_(u), filtered_(true) {}
    TypeE(const EventMap& M, int u, bool recompute = false, SweepStats* stats = nullptr,
          RectangleContainment::Stats* containment_stats = nullptr)
        : P_(M.polygon()), u_(u), filtered_(!recompute),
          E_(std::in_place, M, u, [this](const DoubleStaircase& ds, const Angle& s, std::vector<Family>& out) {
              generate(ds, s, out);
          }, [this](const DoubleStaircase& ds, const Angle& s, FamilyChanges& changes) {
              update(ds, s, changes);
          }, recompute, stats) {
        const RectangleContainment C(M.ray_shooter());
        for (const auto& m : E_->maxima())
            if (contained(C, M.ray_shooter(), m, containment_stats)) out_.push_back(m);
    }
    const std::vector<LocalMaxF>& maxima() const { return out_; }
    // For a shared rotation (FamilyEngine::run_shared): no engine of its own; generator() and
    // updater() for the shared run, and accept() for its maxima.
    FamilyEngine::Generator generator() {
        return [this](const DoubleStaircase& ds, const Angle& s, std::vector<Family>& out) { generate(ds, s, out); };
    }
    FamilyEngine::Updater updater() {
        return [this](const DoubleStaircase& ds, const Angle& s, FamilyChanges& changes) { update(ds, s, changes); };
    }
    // The shared run's maxima for E, after the containment check.
    std::vector<LocalMaxF> accept(const EventMap& M, const std::vector<LocalMaxF>& ms) const {
        const RectangleContainment C(M.ray_shooter());
        std::vector<LocalMaxF> out;
        for (const auto& m : ms)
            if (contained(C, M.ray_shooter(), m, nullptr)) out.push_back(m);
        return out;
    }

   private:
    static Frac fmul(const Frac& a, const Frac& b) { return {a.N * b.N, a.D * b.D}; }
    static Frac fdiv(const Frac& a, const Frac& b) { return {a.N * b.D, a.D * b.N}; }

    // The top side through u; each bottom corner on its edge or at its vertex (id 51 1: the
    // left one at vertex id[2]; id 51 2: the right one at vertex id[3]). A corner is the known
    // boundary point of the bottom side and of its vertical side.
    bool contained(const RectangleContainment& C, const prs::RayShooter& rays, const LocalMaxF& m,
                   RectangleContainment::Stats* stats) const {
        const auto& [L, B, R, T] = m.box;
        const int c = m.th.quadrant();
        const LocalLin U = local_lin(P_.vertex(u_), c);
        const RectangleContainment::Source top{true, u_, {value_at(U.X, m.th.t), value_at(U.Y, m.th.t)}};
        // u on the closed top side: the shots from u test the side, not that u lies on it.
        if (top.local.first < L || R < top.local.first) return false;
        const bool e1 = m.id[0] == 51;
        const bool left_vertex = e1 && m.id[1] == 1, right_vertex = e1 && m.id[1] == 2;
        const int ls = e1 ? m.id[2] : m.id[3], rs = e1 ? m.id[3] : m.id[4];
        const RectangleContainment::Source left{left_vertex, ls, {L, B}}, right{right_vertex, rs, {R, B}};
        return C.contains(m.th, L, B, R, T, top, right, left, left, stats) && cd_detail::feasible_inside(P_, m, rays);
    }

    struct Items {
        std::vector<Step> segments;
        std::vector<int> vertices;
        bool empty() const { return segments.empty() && vertices.empty(); }
    };

    static Items items(const MaintainedStaircase& S, FamilyChanges* changes = nullptr) {
        Items out;
        const auto steps = S.steps();
        if (changes && changes->stats) changes->scanned_steps += steps.size();
        for (const Step& st : steps) {
            if (st.oblique >= 0) out.segments.push_back(st);
            // Every extremal vertex is the lower end of exactly one step.
            if (st.b >= 0) out.vertices.push_back(st.b);
        }
        return out;
    }

    // Pairing (spec/03 3.26). An E rectangle's bottom side lies at one height on both of its
    // staircase items (two oblique segments, or a segment and an extremal vertex), so only
    // pairs whose height ranges overlap can hold one. Incrementally (filtered_), a changed
    // item is paired with the overlapping items of the other staircase, and a pair that
    // starts to overlap later does so at a horizontal alignment of two extremal vertices on
    // opposite staircases (a cross alignment, popped by the double staircase), where it is
    // paired. A family is generated only if it is not live (live_); it stays live until
    // one of its anchors is invalidated, which a step change keeping its edges does not do
    // (3.34). live_by_anchor_ indexes live_ by anchor. The recompute mode generates every
    // overlapping pair's families in each window, as the reference for the incremental one
    // (test_type_cd). A family's conditions no longer refer to the segments, so the filter
    // sets where its interval may start (and, in the recompute mode, end). Hence:
    // - two segments are paired only while they overlap, in both modes. Where they start or
    //   stop overlapping, their ranges share one height, at an endpoint of each; a rectangle
    //   of the pair there has its bottom side at that height, a coincidence (B is fixed by
    //   the family: E1's optimum, E2's contact, E3's foot) that general position excludes.
    //   So the interval's extra length in either mode holds no rectangle in P, and the
    //   containment check removes whatever is reported there;
    // - a vertex and a segment are paired whenever both are on their staircases, in both
    //   modes: where they start or stop overlapping, the rectangle has its corner at the
    //   segment's end, which is generic (an interval end of the old step conditions), so a
    //   filter would give the two modes different ends. That rectangle is now a hand-over.
    struct Range {  // heights in C_theta at the sample orientation
        FieldValue lo, hi;
    };
    static Range ordered(FieldValue a, FieldValue b) { return b < a ? Range{b, a} : Range{a, b}; }
    static bool overlap(const Range& x, const Range& y) { return !(x.hi < y.lo) && !(y.hi < x.lo); }
    static Range low_range(const DoubleStaircase& ds, const Step& L, const Angle& s) {
        return ordered(ds.low().position_at(L.b, s).y, ds.low().position_at(L.a, s).y);
    }
    // The right staircase is in its own axes, a quarter turn on: its x is C_theta's y.
    static Range right_range(const DoubleStaircase& ds, const Step& R, const Angle& s) {
        const Angle s2 = DoubleStaircase::to_right(s);
        return ordered(ds.right().position_at(R.a, s2).x, ds.right().position_at(R.b, s2).x);
    }

    // A step's foot flags: it starts at the left foot (1), it ends at the down foot (2).
    static int foot_flags(const Step& st) { return (st.a < 0 ? 1 : 0) | (st.b < 0 ? 2 : 0); }
    // The anchors a step provides: its oblique edge, and a step with that edge from its
    // starting endpoint and to its ending endpoint; each with the step's foot flags.
    static void keys(StaircaseSide side, const Step& st, std::vector<FamilyAnchor>& out) {
        if (st.oblique < 0) return;
        const int f = foot_flags(st);
        out.push_back({side, FamilyAnchor::Kind::Edge, st.oblique, -1, f});
        out.push_back({side, FamilyAnchor::Kind::StepFrom, st.a, st.oblique, f});
        out.push_back({side, FamilyAnchor::Kind::StepTo, st.b, st.oblique, f});
    }
    static FamilyAnchor foot_anchor(StaircaseSide side, int e, int which) {
        return {side, FamilyAnchor::Kind::FootEdge, e, -1, which};
    }
    // The edges holding the feet: low left, low down, right left, right down.
    static std::array<int, 4> feet(const DoubleStaircase& ds) {
        return {ds.low().left_edge(), ds.low().down_edge(), ds.right().left_edge(), ds.right().down_edge()};
    }

    void generate(const DoubleStaircase& ds, const Angle& s, std::vector<Family>& out) {
        if (filtered_) {
            live_.clear(), live_by_anchor_.clear(), present_.clear();
            std::vector<FamilyAnchor> ks;
            for (const Step& st : ds.low().steps()) keys(StaircaseSide::Low, st, ks);
            for (const Step& st : ds.right().steps()) keys(StaircaseSide::Right, st, ks);
            for (const FamilyAnchor& k : ks) ++present_[k];
            feet_ = feet(ds);
        }
        generate_selected(ds, items(ds.low()), items(ds.right()), out, nullptr, &s);
    }

    // Only pairs of segments that overlap in height at the sample s (both modes: overlap
    // changes only at events, so it is the same throughout a window). In the incremental
    // mode, only families (id and anchors) not live; they are recorded in live_.
    //
    // Each corner's conditions: it lies on its edge, and, on a first or last step, beyond the
    // foot (the old step conditions at a foot, which refer to the foot's edge only). Without
    // the foot conditions, an end where a corner reaches a foot (an E3 configuration) is lost
    // when it is also an end of the E3 family there: both families would run on past it and
    // neither report it (3 local maxima on test_type_cd's 10 polygons, spec/03 3.34). A
    // corner reaching a step's vertex end instead puts a vertex on a side or the corner at a
    // vertex, which another family or type reports (verified hand-overs).
    void generate_selected(const DoubleStaircase& ds, const Items& low, const Items& right,
                           std::vector<Family>& out, FamilyChanges* changes = nullptr, const Angle* s = nullptr) {
        if (changes && changes->stats)
            changes->pair_attempts += low.segments.size() * right.segments.size() +
                low.vertices.size() * right.segments.size() + low.segments.size() * right.vertices.size();
        std::vector<Range> lseg, rseg;
        if (s) {
            for (const Step& L : low.segments) lseg.push_back(low_range(ds, L, *s));
            for (const Step& R : right.segments) rseg.push_back(right_range(ds, R, *s));
        }
        const Charts H{P_};
        const int u = u_;
        const auto [le, de, rle, re] = feet(ds);
        constexpr StaircaseSide Lo = StaircaseSide::Low, Ri = StaircaseSide::Right;
        using Kind = FamilyAnchor::Kind;
        // The point at height y on the line of edge e lies on e: y between its endpoints' heights.
        auto on_edge = [H](int e, int c, const Frac& y) {
            return Charts::ge(y, H.Y(e, c)) * Charts::ge(H.Y(H.P.next(e), c), y);
        };
        // A corner's anchors: the step's key of the given kind, and the edges of its feet.
        auto part = [&](StaircaseSide side, const Step& g, Kind kind) {
            const int f = foot_flags(g);
            const int index = kind == Kind::Edge ? g.oblique : kind == Kind::StepFrom ? g.a : g.b;
            std::vector<FamilyAnchor> a{{side, kind, index, kind == Kind::Edge ? -1 : g.oblique, f}};
            const bool low_side = side == Lo;
            if (f & 1) a.push_back(foot_anchor(side, low_side ? le : rle, 0));
            if (f & 2) a.push_back(foot_anchor(side, low_side ? de : re, 1));
            return a;
        };
        auto join = [](std::vector<FamilyAnchor> a, const std::vector<FamilyAnchor>& b) {
            a.insert(a.end(), b.begin(), b.end());
            return a;
        };
        // The bottom-left corner (cx, y) on the low step g: on its edge, right of eta-bar(u)
        // on a first step, above delta-bar(u) on a last one.
        auto low_conds = [H, u, le, de, on_edge](const Step& g) {
            const int f = foot_flags(g), e = g.oblique;
            return [H, u, le, de, on_edge, f, e](int c, const Frac& y, std::vector<Poly>& out) {
                out.push_back(on_edge(e, c, y));
                if (f & 1) out.push_back(Charts::ge(H.x_on(e, c, y), H.x_on(le, c, H.Y(u, c))));
                if (f & 2) out.push_back(Charts::ge(y, H.y_on(de, c, H.X(u, c))));
            };
        };
        // The bottom-right corner on the right step g (in C_theta): on its edge, above the
        // right staircase's left foot on its first step, left of lambda-bar(u) on its last.
        auto right_conds = [H, u, rle, re, on_edge](const Step& g) {
            const int f = foot_flags(g), e = g.oblique;
            return [H, u, rle, re, on_edge, f, e](int c, const Frac& y, std::vector<Poly>& out) {
                out.push_back(on_edge(e, c, y));
                if (f & 1) out.push_back(Charts::ge(y, H.y_on(rle, c, H.X(u, c))));
                if (f & 2) out.push_back(Charts::ge(H.x_on(re, c, H.Y(u, c)), H.x_on(e, c, y)));
            };
        };
        using Conds = std::function<void(int, const Frac&, std::vector<Poly>&)>;
        auto add = [&](std::vector<int> id, std::vector<FamilyAnchor> anchors, std::function<std::array<Frac, 4>(int)> rect,
                       std::function<std::vector<Poly>(int)> conditions) {
            if (filtered_) {
                std::sort(anchors.begin(), anchors.end());
                if (!live_.insert({id, anchors}).second) return;
                for (const FamilyAnchor& a : anchors) live_by_anchor_[a].insert({id, anchors});
            }
            Family f;
            f.id = std::move(id);
            f.anchors = std::move(anchors);
            f.rect = std::move(rect);
            f.conditions = std::move(conditions);
            out.push_back(std::move(f));
        };
        // Both corners at height B(c), on the low step L and the right step R.
        auto edges_family = [&](std::vector<int> id, std::vector<FamilyAnchor> anchors, std::function<Frac(int)> B,
                                const Step& L, const Step& R, std::function<std::vector<Poly>(int)> extra = {}) {
            const int el = L.oblique, er = R.oblique;
            add(std::move(id), std::move(anchors), [H, u, B, el, er](int c) {
                const Frac y = B(c);
                return std::array<Frac, 4>{H.x_on(el, c, y), y, H.x_on(er, c, y), H.Y(u, c)};
            }, [B, lc = Conds(low_conds(L)), rc = Conds(right_conds(R)), extra](int c) {
                const Frac y = B(c);
                std::vector<Poly> g;
                lc(c, y, g);
                rc(c, y, g);
                if (extra)
                    for (Poly& x : extra(c)) g.push_back(std::move(x));
                return g;
            });
        };
        auto reflex = [&](int w) { return w >= 0 && P_.is_reflex(w); };
        auto incident = [&](int e, int w) { return w >= 0 && (e == w || e == P_.prev(w)); };
        for (size_t li = 0; li < low.segments.size(); ++li)
            for (size_t ri = 0; ri < right.segments.size(); ++ri) {
                const Step& L = low.segments[li];
                const Step& R = right.segments[ri];
                if (s && !overlap(lseg[li], rseg[ri])) continue;
                const int el = L.oblique, er = R.oblique;
                {  // E1: B at the optimum, (k T - c0) / (2k).
                    auto slope = [H](int e, int c) {
                        const LocalLin E1 = local_lin(H.P.vertex(e), c), E2 = local_lin(H.P.vertex(H.P.next(e)), c);
                        return Frac{E2.X - E1.X, E2.Y - E1.Y};
                    };
                    auto k = [slope, el, er](int c) { return b_detail::frac_sub(slope(er, c), slope(el, c)); };
                    auto B = [H, u, k, el, er](int c) {
                        const Frac zero{Poly{}, Poly{Rational(1)}};
                        const Frac c0 = b_detail::frac_sub(H.x_on(er, c, zero), H.x_on(el, c, zero));
                        const Frac kk = k(c);
                        return fdiv(b_detail::frac_sub(fmul(kk, H.Y(u, c)), c0), fmul(Frac{Poly{Rational(2)}, Poly{Rational(1)}}, kk));
                    };
                    edges_family({51, 0, el, er}, join(part(Lo, L, Kind::Edge), part(Ri, R, Kind::Edge)), B, L, R, [k](int c) {
                        const Frac kk = k(c);
                        return std::vector<Poly>{kk.N * kk.D};  // k > 0 (a maximum in B)
                    });
                }
                if (reflex(L.a) && !incident(el, L.a)) {  // E2: the left contact p = L.a
                    const int p = L.a;
                    edges_family({52, 0, p, el, er}, join(part(Lo, L, Kind::StepFrom), part(Ri, R, Kind::Edge)),
                                 [H, p, el](int c) { return H.y_on(el, c, H.X(p, c)); }, L, R);
                }
                if (reflex(R.b) && !incident(er, R.b)) {  // E2: the right contact v = R.b
                    const int v = R.b;
                    edges_family({52, 1, v, el, er}, join(part(Lo, L, Kind::Edge), part(Ri, R, Kind::StepTo)),
                                 [H, v, er](int c) { return H.y_on(er, c, H.X(v, c)); }, L, R);
                }
                if (L.a < 0 && el != le) {  // E3: the left side through eta-bar(u)
                    edges_family({53, 0, le, el, er}, join(part(Lo, L, Kind::StepFrom), part(Ri, R, Kind::Edge)),
                                 [H, u, el, le](int c) { return H.y_on(el, c, H.x_on(le, c, H.Y(u, c))); }, L, R);
                }
                if (R.b < 0 && er != re) {  // E3: the right side through lambda-bar(u)
                    edges_family({53, 1, re, el, er}, join(part(Lo, L, Kind::Edge), part(Ri, R, Kind::StepTo)),
                                 [H, u, er, re](int c) { return H.y_on(er, c, H.x_on(re, c, H.Y(u, c))); }, L, R);
                }
            }
        // E1 with a corner on a vertex: the bottom side at that vertex's height.
        for (size_t wi = 0; wi < low.vertices.size(); ++wi)
            for (size_t ri = 0; ri < right.segments.size(); ++ri) {
                const int w = low.vertices[wi];
                const Step& R = right.segments[ri];
                const int er = R.oblique;
                add({51, 1, w, er}, join({vertex_anchor(Lo, w)}, part(Ri, R, Kind::Edge)), [H, u, w, er](int c) {
                    const Frac y = H.Y(w, c);
                    return std::array<Frac, 4>{H.X(w, c), y, H.x_on(er, c, y), H.Y(u, c)};
                }, [H, w, rc = Conds(right_conds(R))](int c) {
                    std::vector<Poly> g;
                    rc(c, H.Y(w, c), g);
                    return g;
                });
            }
        for (size_t wi = 0; wi < right.vertices.size(); ++wi)
            for (size_t li = 0; li < low.segments.size(); ++li) {
                const int w = right.vertices[wi];
                const Step& L = low.segments[li];
                const int el = L.oblique;
                add({51, 2, el, w}, join(part(Lo, L, Kind::Edge), {vertex_anchor(Ri, w)}), [H, u, w, el](int c) {
                    const Frac y = H.Y(w, c);
                    return std::array<Frac, 4>{H.x_on(el, c, y), y, H.X(w, c), H.Y(u, c)};
                }, [H, w, lc = Conds(low_conds(L))](int c) {
                    std::vector<Poly> g;
                    lc(c, H.Y(w, c), g);
                    return g;
                });
            }
    }

    // The current items of the changed steps, and the vertices that joined, after updating
    // present_; anchors that no step provides any more are invalidated.
    Items changed_items(const MaintainedStaircase& S, StaircaseSide side, const StaircaseChanges& log,
                        FamilyChanges& changes) {
        Items found;
        std::vector<FamilyAnchor> gone, came;
        for (const Step& st : S.removed_steps()) keys(side, st, gone);
        for (const Step& st : S.added_steps()) keys(side, st, came);
        for (const FamilyAnchor& k : gone) --present_[k];
        for (const FamilyAnchor& k : came) ++present_[k];
        for (const FamilyAnchor& k : gone) {
            const auto it = present_.find(k);
            if (it == present_.end()) continue;  // already invalidated
            if (it->second < 0) throw std::logic_error("TypeE: a removed step was not on the staircase");
            if (it->second == 0) {
                changes.invalidated.push_back(k);
                present_.erase(it);
            }
        }
        for (int a : log.step_starts)
            if (auto st = S.step_starting_at(a); st && st->oblique >= 0) found.segments.push_back(*st);
        for (const auto& [w, change] : log.vertex_changes) {
            if (change == 0) continue;
            changes.invalidated.push_back(vertex_anchor(side, w));
            if (change > 0) found.vertices.push_back(w);
        }
        return found;
    }

    // Live ids with an invalidated anchor (from index `from` of changes.invalidated) are no
    // longer live; the engine drops their families.
    void drop_live(FamilyChanges& changes, size_t from) {
        for (size_t i = from; i < changes.invalidated.size(); ++i) {
            const auto it = live_by_anchor_.find(changes.invalidated[i]);
            if (it == live_by_anchor_.end()) continue;
            const std::set<Live> keys = std::move(it->second);
            live_by_anchor_.erase(it);
            for (const Live& key : keys) {
                if (!live_.erase(key)) continue;
                for (const FamilyAnchor& b : key.second)
                    if (const auto kt = live_by_anchor_.find(b); kt != live_by_anchor_.end()) {
                        kt->second.erase(key);
                        if (kt->second.empty()) live_by_anchor_.erase(kt);
                    }
                ++changes.live_dropped;
            }
        }
    }

    void update(const DoubleStaircase& ds, const Angle& sample, FamilyChanges& changes) {
        const Angle* s = filtered_ ? &sample : nullptr;
        const StaircaseChanges low(ds.low()), right(ds.right());
        const size_t invalidated_before = changes.invalidated.size();
        Items fresh_low = changed_items(ds.low(), StaircaseSide::Low, low, changes);
        Items fresh_right = changed_items(ds.right(), StaircaseSide::Right, right, changes);
        // A foot moved to another edge (a ray event): the families at that foot change, with
        // its step.
        const std::array<int, 4> now = feet(ds);
        for (int i = 0; i < 4; ++i) {
            if (now[static_cast<size_t>(i)] == feet_[static_cast<size_t>(i)]) continue;
            const bool low_side = i < 2, left = i % 2 == 0;
            const StaircaseSide side = low_side ? StaircaseSide::Low : StaircaseSide::Right;
            changes.invalidated.push_back(foot_anchor(side, feet_[static_cast<size_t>(i)], left ? 0 : 1));
            const MaintainedStaircase& S = low_side ? ds.low() : ds.right();
            const auto st = left ? S.step_starting_at(Step::left_foot) : S.step_ending_at(Step::down_foot);
            if (st && st->oblique >= 0) (low_side ? fresh_low : fresh_right).segments.push_back(*st);
        }
        feet_ = now;
        if (s) drop_live(changes, invalidated_before);
        const size_t start = changes.families.size();
        if (!fresh_low.empty()) generate_selected(ds, fresh_low, items(ds.right(), &changes), changes.families, &changes, s);
        changes.count_generated(LowStep, start);
        const size_t after_low = changes.families.size();
        if (!fresh_right.empty()) generate_selected(ds, items(ds.low(), &changes), fresh_right, changes.families, &changes, s);
        changes.count_generated(RightStep, after_low);
        if (!s) return;
        // Cross alignments: pairs of items at the two aligned vertices may start to overlap.
        const size_t after_right = changes.families.size();
        for (const auto& [a, b] : ds.popped_pairs())
            for (const auto& [lv, rv] : {std::make_pair(a, b), std::make_pair(b, a)}) {
                if (!ds.low().is_extremal(lv) || !ds.right().is_extremal(rv)) continue;
                Items li, ri;
                for (const auto& st : {ds.low().step_starting_at(lv), ds.low().step_ending_at(lv)})
                    if (st && st->oblique >= 0) li.segments.push_back(*st);
                if (ds.low().step_ending_at(lv)) li.vertices.push_back(lv);
                for (const auto& st : {ds.right().step_starting_at(rv), ds.right().step_ending_at(rv)})
                    if (st && st->oblique >= 0) ri.segments.push_back(*st);
                if (ds.right().step_ending_at(rv)) ri.vertices.push_back(rv);
                generate_selected(ds, li, ri, changes.families, &changes, s);
            }
        changes.count_generated(PoppedPair, after_right);
    }

    const prs::SimplePolygon& P_;
    int u_;
    bool filtered_;
    std::array<int, 4> feet_{-1, -1, -1, -1};  // the feet's edges at the last update (incremental mode)
    std::map<FamilyAnchor, int> present_;  // Edge, StepFrom and StepTo: how many steps provide it
    using Live = std::pair<std::vector<int>, std::vector<FamilyAnchor>>;  // id, sorted anchors
    std::set<Live> live_;
    std::map<FamilyAnchor, std::set<Live>> live_by_anchor_;
    std::optional<FamilyEngine> E_;  // empty for a type constructed with DeferredFamilies
    std::vector<LocalMaxF> out_;
};

}  // namespace choi
