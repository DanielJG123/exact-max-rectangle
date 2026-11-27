// The staircase S_theta(u) maintained through the rotation (Section 4.2, Lemmas 9-12).
//
// State: the steps of S_theta(u) in a balanced search tree T (std::set: inserts and
// deletes in O(log n), searched by height for the ray events), the edges holding the
// two feet eta-bar(u) (left foot) and delta-bar(u) (down foot), and the event queue Q
// of u (a std::set ordered by orientation, so the candidates of a disappearing step can
// be deleted, as Lemma 12 requires).
//
// Each step carries its next candidate event, found from the event map (Lemma 12):
// - a step (a, b) between two vertices: the merge with the next step (delta(a) meets
//   b), and the next entry of C(a, b): eta(b) meets a vertex (split), or the hinge
//   crosses an edge (type change A <-> B);
// - the first step (eta-bar(u), b): the next entry of L(u, e) for the edge e holding
//   eta-bar(u) (delta(eta-bar(u)) meets a vertex), the next vertex of V(b) met by eta(b),
//   and the hinge crossing an edge;
// - the last step (a, delta-bar(u)): L(u, e) for the edge e holding delta-bar(u), the
//   next vertex of V(a) met by delta(a), and the hinge crossing an edge.
// The hinge of a first or last step can only cross an edge that the two rays through it
// (delta(eta-bar(u)) or delta(a) down, eta(b) or eta(delta-bar(u)) left) hit just beyond
// it, so the hinge event comes from the edges those rays hit: by binary search on V(b) or
// V(a), and by ray shooting from a foot, O(log n) each. Those queries are repeated at
// every entry of V(b), V(a) and L(u, e) popped for the step, which is when the edges hit
// can change.
// Ray events come from V(u) sorted angularly: the next vertex met by eta(u) or delta(u).
//
// A candidate is checked when it is popped; one that does not change the staircase is
// dropped and the step's next candidate is scheduled. Where the paper leaves the update
// rule or the candidate source open, the reading used is in spec/03 (Sections 3.5, 3.6).
//
// The rotation runs over the interval of orientations in which the closed lower-left
// quadrant at u lies in P near u (where S_theta(u) is defined, see staircase.hpp): it
// starts when the edge to next(u) leaves the quadrant and ends when the edge from
// prev(u) enters it.
#pragma once

#include "choi/event_map.hpp"
#include "choi/infinitesimal.hpp"
#include "choi/order_labels.hpp"
#include "choi/staircase.hpp"

#include <array>
#include <cstdlib>
#include <iostream>
#include <optional>
#include <set>
#include <string>
#include <tuple>

namespace choi {

class MaintainedStaircase {
   public:
    static constexpr int L = Step::left_foot, D = Step::down_foot;
    // Candidates at the same orientation are processed in this order. A foot hinge comes
    // before the L(u, e) entries: when a foot's own edge turns horizontal (vertical), the
    // hinge reaches it at the same instant as the entry for that edge's endpoint.
    enum Src { Merge, CList, Hinge, LLeft, LDown, VSplit, VDelta, RayEta, RayDelta, NumSrc };
    static const char* src_name(int s) {
        static const char* names[] = {"merge", "C(a,b)", "foot hinge", "L(u,e) left foot", "L(u,e) down foot",
                                      "V(b) eta(b)", "V(a) delta(a)", "ray eta(u)", "ray delta(u)"};
        return names[s];
    }
    struct Stats {
        std::array<long, NumSrc> accepted{}, rejected{};
        long eta_jump = 0, eta_tip_removed = 0, eta_edge = 0;      // ray events of eta(u)
        long delta_nearer = 0, delta_nearer_tip = 0, delta_farther = 0, delta_edge = 0;  // ray events of delta(u)
        long steps_built_at_ray_events = 0;
        long hinge_by_visibility = 0, hinge_by_ray_shooting = 0;  // hinge edge queries
        long relabelled = 0;                                     // order labels changed
    };

    // The orientations (start, end) over which S_theta(u) is defined.
    static std::pair<Angle, Angle> rotation_range(const prs::SimplePolygon& P, int u) {
        Angle s = alignment_angle(P.vertex(u), P.vertex(P.next(u)), Dir::MinusX);
        Angle e = alignment_angle(P.vertex(u), P.vertex(P.prev(u)), Dir::MinusY);
        if (e <= s) e = e.shifted(1);
        return {s, e};
    }

    // The rotation of u over its whole range, or from `from` (a rational orientation in
    // the range) and up to `until`.
    MaintainedStaircase(const EventMap& M, int u, const Angle* from = nullptr, const Angle* until = nullptr)
        : M_(M), P_(M.polygon()), u_(u), n_(P_.size()), ext_count_(static_cast<size_t>(P_.size()), 0) {
        if (!P_.is_reflex(u)) throw std::invalid_argument("choi: maintained staircase of a convex vertex");
        std::tie(start_, end_) = rotation_range(P_, u);
        if (from) {
            if (*from < start_ || !(*from < end_) || !from->t.is_rational())
                throw std::invalid_argument("choi: start outside the rotation range, or irrational");
            start_ = *from;
        }
        if (until && *until < end_) end_ = *until;
        now_ = start_;
        // Initial staircase, just after the start (Lemma 12: "initially we construct S(u)").
        const auto S0 = staircase(P_, M_.V(u_), u_, start_.quadrant(), Infinitesimal::after(start_.t.rational_value()));
        le_ = S0.left_edge;
        de_ = S0.down_edge;
        std::vector<Step> init;
        for (const auto& s : S0.steps) init.push_back({s.a, s.b, s.oblique});
        replace({}, init);
        schedule_ray(RayEta, nullptr);
        schedule_ray(RayDelta, nullptr);
    }
    ~MaintainedStaircase() {
        for (Node* x : T_) delete x;
    }
    MaintainedStaircase(const MaintainedStaircase&) = delete;
    MaintainedStaircase& operator=(const MaintainedStaircase&) = delete;

    const Angle& start() const { return start_; }
    const Angle& end() const { return end_; }
    const Angle& now() const { return now_; }
    int u() const { return u_; }
    int left_edge() const { return le_; }
    int down_edge() const { return de_; }
    const Stats& stats() const { return stats_; }
    // Orientations at which the staircase changed.
    const std::vector<Angle>& events() const { return events_; }
    // Source (Src) of the last change. One change at most happens per orientation.
    int last_change_source() const { return last_src_; }
    std::vector<Step> steps() const {
        std::vector<Step> out;
        for (const Node* x : T_) out.push_back({x->a, x->b, x->o});
        return out;
    }
    // Orientation of the next queued candidate, if it is before the end.
    std::optional<Angle> peek() const {
        if (Q_.empty() || Q_.begin()->c.th >= end_) return std::nullopt;
        return Q_.begin()->c.th;
    }
    // Process every queued event at an orientation < th.
    void advance_to(const Angle& th) {
        while (auto p = peek()) {
            if (!(*p < th)) break;
            process_next();
        }
    }
    // Process the next queued candidate (with all its consequences). False if none.
    bool process_next() {
        if (!peek()) return false;
        const QEntry e = *Q_.begin();
        Q_.erase(Q_.begin());
        now_ = e.c.th;
        // A candidate at the orientation of a change already made: two events coincide (spec/03,
        // A4), and the result would depend on which is processed first. The paper's general
        // position does not exclude this (it can happen when a hinge passes through a vertex,
        // or by symmetry); its event handling assumes it away. Under decision D1(a) the input is
        // rejected. Candidates that meet by construction never get here: a step created by a
        // change skips candidates at its own creation angle, and a hinge event, which comes
        // first, replaces the step whose L(u, e) entry falls at the same instant.
        if (!events_.empty() && events_.back() == now_)
            throw prs::DegenerateInput("maintained staircase of u = " + std::to_string(u_) + ": " +
                                       src_name(e.c.src) + " candidate at the orientation of a " + src_name(last_src_) +
                                       " change (" + std::to_string(now_.approx()) + ")");
        bool changed;
        try {
            if (e.owner) {
                e.owner->ev = Q_.end();
                e.owner->has_ev = false;
                changed = handle_step_event(e.owner, e.c);
                if (!changed) schedule(e.owner, &e.c);
            } else {
                changed = handle_ray_event(e.c);
                schedule_ray(e.c.src, &e.c);
            }
        } catch (const std::domain_error& err) {
            unexpected(std::string(src_name(e.c.src)) + " event: " + err.what());
        }
        (changed ? stats_.accepted : stats_.rejected)[e.c.src]++;
        if (trace()) {
            std::cerr << "  u " << u_ << " @" << now_.approx() << " " << src_name(e.c.src) << " #" << e.c.idx
                      << (changed ? " applied:" : " dropped:");
            for (const Node* x : T_) std::cerr << " (" << x->a << "," << x->b << (x->o >= 0 ? ",e" + std::to_string(x->o) : "") << ")";
            std::cerr << " le " << le_ << " de " << de_ << '\n';
        }
        if (changed) {
            events_.push_back(now_);
            last_src_ = e.c.src;
        }
        return true;
    }

    // Polygon vertex v is an extremal vertex of the staircase now (O(1)).
    bool is_extremal(int v) const { return ext_count_[static_cast<size_t>(v)] > 0; }
    // The step (a, b) with a_x <= x < b_x at orientation `at` (by default now), by binary
    // search on T. `at` must not be past the next queued event, so the steps are current.
    std::optional<Step> step_at_x(const FieldValue& x, const Angle* at = nullptr) const {
        eval_ = at;
        auto it = T_.lower_bound(XQuery{x});
        std::optional<Step> out;
        if (it != T_.end() && sgn(position((*it)->a).x - x) <= 0) out = Step{(*it)->a, (*it)->b, (*it)->o};
        eval_ = nullptr;
        return out;
    }

    // Position of an extremal vertex (vertex index, L or D) at the current orientation.
    LocalValue position(int w) const { return position_at(w, eval_ ? *eval_ : now_); }
    LocalValue position_at(int w, const Angle& a) const {
        if (w >= 0) return local_at(P_.vertex(w), a);
        const int q = a.quadrant();
        if (w == L) return {value_at(foot_x(le_, q), a.t), value_at(local_lin(P_.vertex(u_), q).Y, a.t)};
        return {value_at(local_lin(P_.vertex(u_), q).X, a.t), value_at(foot_y(de_, q), a.t)};
    }

   private:
    static bool trace() {
        static const bool on = std::getenv("CHOI_TRACE") != nullptr;
        return on;
    }
    struct Cand {
        Angle th;
        int src = 0;
        long idx = 0;
    };
    static int compare_cand(const Cand& x, const Cand& y) {
        if (int c = compare(x.th, y.th)) return c;
        if (x.src != y.src) return x.src < y.src ? -1 : 1;
        if (x.idx != y.idx) return x.idx < y.idx ? -1 : 1;
        return 0;
    }
    struct Node;
    struct QEntry {
        Cand c;
        long seq;
        Node* owner;
    };
    struct QLess {
        bool operator()(const QEntry& x, const QEntry& y) const {
            if (int c = compare_cand(x.c, y.c)) return c < 0;
            return x.seq < y.seq;
        }
    };
    using Queue = std::set<QEntry, QLess>;
    struct HingeEntry {
        Angle th;
        int edge;
    };
    struct Node {
        int a, b, o;
        OrderLabel label;  // order along the staircase (order_labels.hpp)
        Queue::iterator ev;
        bool has_ev = false;
        std::vector<HingeEntry> hinge;  // first and last step only
    };
    struct HeightQuery {
        FieldValue y;
    };
    struct XQuery {
        FieldValue x;
    };
    struct TLess {
        using is_transparent = void;
        const MaintainedStaircase* self;
        bool operator()(const Node* x, const Node* y) const { return x->label < y->label; }
        // A step precedes height h when it lies entirely above it (its lower end is above h).
        bool operator()(const Node* x, const HeightQuery& h) const { return sgn(self->position(x->b).y - h.y) > 0; }
        bool operator()(const HeightQuery& h, const Node* x) const { return sgn(h.y - self->position(x->a).y) > 0; }
        // A step precedes abscissa x when it lies entirely left of it (b_x <= x).
        bool operator()(const Node* n, const XQuery& q) const { return sgn(self->position(n->b).x - q.x) <= 0; }
        bool operator()(const XQuery& q, const Node* n) const { return sgn(q.x - self->position(n->a).x) < 0; }
    };

    // Left foot X and down foot Y, as rational functions of t in quadrant q.
    Frac foot_x(int f, int q) const {
        const LocalLin F1 = local_lin(P_.vertex(f), q), F2 = local_lin(P_.vertex(P_.next(f)), q);
        const LocalLin U = local_lin(P_.vertex(u_), q);
        const Poly dX = F2.X - F1.X, dY = F2.Y - F1.Y;
        return {F1.X * dY + (U.Y - F1.Y) * dX, dY};
    }
    Frac foot_y(int f, int q) const {
        const LocalLin F1 = local_lin(P_.vertex(f), q), F2 = local_lin(P_.vertex(P_.next(f)), q);
        const LocalLin U = local_lin(P_.vertex(u_), q);
        const Poly dX = F2.X - F1.X, dY = F2.Y - F1.Y;
        return {F1.Y * dX + (U.X - F1.X) * dY, dX};
    }
    Frac coord(int w, bool x, int q) const {  // X or Y of an extremal vertex as a function of t
        if (w >= 0) {
            const LocalLin W = local_lin(P_.vertex(w), q);
            return frac(x ? W.X : W.Y);
        }
        const LocalLin U = local_lin(P_.vertex(u_), q);
        if (w == L) return x ? foot_x(le_, q) : frac(U.Y);
        return x ? frac(U.X) : foot_y(de_, q);
    }
    // Sign of the x (or y) component of edge e's direction just after the current orientation.
    int edge_dir_after(int e, bool x) const {
        const int q = now_.quadrant();
        const LocalLin A = local_lin(P_.vertex(e), q), B = local_lin(P_.vertex(P_.next(e)), q);
        return sign_after(x ? B.X - A.X : B.Y - A.Y, now_.t);
    }
    // Edge e runs down and to the right (from its first to its second vertex) just after now.
    bool down_right_after(int e) const { return edge_dir_after(e, true) > 0 && edge_dir_after(e, false) < 0; }
    // y on the line of edge e at x (current orientation).
    FieldValue line_y_at(int e, const FieldValue& x) const {
        const LocalValue A = local_at(P_.vertex(e), now_), B = local_at(P_.vertex(P_.next(e)), now_);
        return A.y + (x - A.x) * (B.y - A.y) / (B.x - A.x);
    }
    FieldValue line_x_at(int e, const FieldValue& y) const {
        const LocalValue A = local_at(P_.vertex(e), now_), B = local_at(P_.vertex(P_.next(e)), now_);
        return A.x + (y - A.y) * (B.x - A.x) / (B.y - A.y);
    }

    // ---- candidate search ----
    template <class E>
    std::optional<Cand> next_in(const std::vector<E>& list, int src, const Cand* after) const {
        const Angle& ref = after ? after->th : now_;
        const int turns = ref.q >= 0 ? ref.q / 4 : -((-ref.q + 3) / 4);
        const Angle loc(ref.q - 4 * turns, ref.t);
        size_t i = static_cast<size_t>(
            std::lower_bound(list.begin(), list.end(), loc, [](const E& e, const Angle& a) { return e.th < a; }) -
            list.begin());
        while (i < list.size() && list[i].th == loc) {
            const bool skip = !after || src < after->src || (src == after->src && static_cast<long>(i) <= after->idx);
            if (!skip) break;
            ++i;
        }
        if (i < list.size()) return Cand{list[i].th.shifted(turns), src, static_cast<long>(i)};
        if (!list.empty()) return Cand{list[0].th.shifted(turns + 1), src, 0};
        return std::nullopt;
    }
    static void take_min(std::optional<Cand>& best, const std::optional<Cand>& c) {
        if (c && (!best || compare_cand(*c, *best) < 0)) best = c;
    }

    // The edges the hinge of a first or last step can hit next (spec/03, Section 3.6).
    // Just before the hinge r reaches an edge g, both rays through r (the one from the
    // step's upper end down, the one from its lower end leftward) hit g just beyond r,
    // except a ray whose source lies on g, which never hits it. So g is among the edges
    // hit by the two rays (Lemma 12: "binary search on L(u, e) and V(v) with queries
    // delta(eta-bar(u)) and eta(v)"):
    // - type (B): g is the oblique edge (the oblique segment shrinks to the hinge);
    // - first step (eta-bar(u), b): eta(b), by binary search on V(b), and delta(eta-bar(u));
    // - last step (a, delta-bar(u)): delta(a), by binary search on V(a), and eta(delta-bar(u));
    // - single step (eta-bar(u), delta-bar(u)): delta(eta-bar(u)) and eta(delta-bar(u)).
    // A ray from a foot is answered by ray shooting (the structure of Lemma 5). The edge a
    // ray hits changes only when it meets a vertex (entries of V(b), V(a), L(u, e)) or when
    // a foot changes edge (a ray event), and the step is rescheduled at each of these.
    std::vector<int> hinge_edges(const Node* x, const Angle& ref) {
        if (x->o >= 0) return {x->o};
        std::vector<int> out;
        if (x->a == L) {
            if (x->b >= 0) {
                ++stats_.hinge_by_visibility;
                out.push_back(M_.edge_hit_after(x->b, ref, Dir::MinusX));
            } else {
                ++stats_.hinge_by_ray_shooting;
                out.push_back(foot_ray_edge(ref, true));
            }
            ++stats_.hinge_by_ray_shooting;
            out.push_back(foot_ray_edge(ref, false));
        } else {
            ++stats_.hinge_by_visibility;
            out.push_back(M_.edge_hit_after(x->a, ref, Dir::MinusY));
            ++stats_.hinge_by_ray_shooting;
            out.push_back(foot_ray_edge(ref, true));
        }
        if (out[0] == out[1]) out.pop_back();
        return out;
    }
    // The edge hit just after ref by eta(delta-bar(u)) (from_down) or by delta(eta-bar(u)).
    // It stays the same until the next entry of L(u, e) for the edge e holding that foot, or
    // the next ray event moving the foot, so the ray is shot at a rational orientation
    // before both.
    int foot_ray_edge(const Angle& ref, bool from_down) const {
        const Cand strict{ref, NumSrc, 0};
        Angle ub = end_;
        const auto& Llist = from_down ? M_.L_down(u_, de_) : M_.L_left(u_, le_);
        if (auto c = next_in(Llist, from_down ? LDown : LLeft, &strict); c && c->th < ub) ub = c->th;
        const auto& rays = from_down ? M_.met_downward(u_) : M_.met_leftward(u_);
        if (auto c = next_in(rays, from_down ? RayDelta : RayEta, &strict); c && c->th < ub) ub = c->th;
        const Angle th = angle_between(ref, ub);
        const Rational t = th.t.rational_value();
        const int q = th.quadrant();
        auto eval = [&](const Poly& p) {
            Rational v = 0;
            for (auto it = p.rbegin(); it != p.rend(); ++it) v = v * t + *it;
            return v;
        };
        const LocalLin U = local_lin(P_.vertex(u_), q);
        const Frac f = from_down ? foot_y(de_, q) : foot_x(le_, q);
        const Rational fv = eval(f.N) / eval(f.D);
        const prs::Point src = from_down ? world_of(eval(U.X), fv, q, t) : world_of(fv, eval(U.Y), q, t);
        const auto W = world_axis(q, from_down ? Dir::MinusX : Dir::MinusY);
        const prs::Hit h = M_.ray_shooter().shoot(src, prs::Point(eval(W.first), eval(W.second)));
        if (h.kind != prs::Hit::Edge || sgn(h.t) <= 0)
            unexpected(std::string(from_down ? "eta(delta-bar(u))" : "delta(eta-bar(u))") +
                       " does not leave through the relative interior of an edge");
        return h.index;
    }
    // Orientations at which the hinge of x lies on one of the edges (cubic or quartic in t).
    void build_hinge(Node* x, const std::vector<int>& edges) {
        x->hinge.clear();
        const int viewer = x->a == L && x->b == D ? u_ : (x->a == L ? x->b : x->a);
        for (int e : edges) {
            for (int q = 0; q < 4; ++q) {
                const Frac X = coord(x->a, true, q), Y = coord(x->b, false, q);
                const LocalLin E1 = local_lin(P_.vertex(e), q), E2 = local_lin(P_.vertex(P_.next(e)), q);
                bool flat = false;
                const auto roots = roots_in_quadrant(corner_on_line(X, Y, E1, E2), q, &flat);
                for (const Angle& th : roots) {
                    if (sign_at(X.D, th.t) == 0 || sign_at(Y.D, th.t) == 0) continue;
                    const LocalValue r{value_at(X, th.t), value_at(Y, th.t)};
                    if (!on_closed_segment(local_at(P_.vertex(e), th), local_at(P_.vertex(P_.next(e)), th), r)) continue;
                    // The feet are on their edges and the step is oriented (a upper-left of b).
                    if (!feet_on_edges(x, th)) continue;
                    const LocalValue A{value_at(coord(x->a, true, q), th.t), value_at(coord(x->a, false, q), th.t)};
                    const LocalValue B{value_at(coord(x->b, true, q), th.t), value_at(coord(x->b, false, q), th.t)};
                    if (!(sgn(A.x - B.x) < 0 && sgn(A.y - B.y) > 0)) continue;
                    if (!M_.sees_point_on_edge(viewer, e, r, th)) continue;
                    x->hinge.push_back({th, e});
                }
            }
        }
        std::stable_sort(x->hinge.begin(), x->hinge.end(),
                         [](const HingeEntry& a, const HingeEntry& b) { return a.th < b.th; });
    }
    bool feet_on_edges(const Node* x, const Angle& th) const {
        const int q = th.quadrant();
        const LocalLin U = local_lin(P_.vertex(u_), q);
        if (x->a == L) {
            const LocalValue f{value_at(foot_x(le_, q), th.t), value_at(U.Y, th.t)};
            if (!on_closed_segment(local_at(P_.vertex(le_), th), local_at(P_.vertex(P_.next(le_)), th), f)) return false;
        }
        if (x->b == D) {
            const LocalValue f{value_at(U.X, th.t), value_at(foot_y(de_, q), th.t)};
            if (!on_closed_segment(local_at(P_.vertex(de_), th), local_at(P_.vertex(P_.next(de_)), th), f)) return false;
        }
        return true;
    }

    void schedule(Node* x, const Cand* after) {
        if (x->has_ev) {
            Q_.erase(x->ev);
            x->has_ev = false;
        }
        std::optional<Cand> best;
        const bool first = x->a == L, last = x->b == D;
        if (!first && !last) {
            const std::vector<EventMap::DirEntry> merge{{alignment_angle(P_.vertex(x->a), P_.vertex(x->b), Dir::MinusY), x->b}};
            take_min(best, next_in(merge, Merge, after));
            take_min(best, next_in(M_.C(x->a, x->b), CList, after));
        } else {
            build_hinge(x, hinge_edges(x, after ? after->th : now_));
            take_min(best, next_in(x->hinge, Hinge, after));
            if (first) {
                take_min(best, next_in(M_.L_left(u_, le_), LLeft, after));
                if (x->b >= 0) take_min(best, next_in(M_.met_leftward(x->b), VSplit, after));
            }
            if (last) {
                take_min(best, next_in(M_.L_down(u_, de_), LDown, after));
                if (x->a >= 0) take_min(best, next_in(M_.met_downward(x->a), VDelta, after));
            }
        }
        if (best && best->th < end_) {
            x->ev = Q_.insert({*best, seq_++, x}).first;
            x->has_ev = true;
        }
    }
    void schedule_ray(int src, const Cand* after) {
        const auto& list = src == RayEta ? M_.met_leftward(u_) : M_.met_downward(u_);
        if (auto c = next_in(list, src, after); c && c->th < end_) Q_.insert({*c, seq_++, nullptr});
    }

    // ---- the tree ----
    using TSet = std::set<Node*, TLess>;
    Node* first_node() const { return *T_.begin(); }
    Node* last_node() const { return *T_.rbegin(); }
    Node* succ(Node* x) const {
        auto it = std::next(T_.find(x));
        return it == T_.end() ? nullptr : *it;
    }
    Node* pred(Node* x) const {
        auto it = T_.find(x);
        return it == T_.begin() ? nullptr : *std::prev(it);
    }
    // Replace the consecutive steps `old` by `fresh` (in order), and schedule the new ones.
    void replace(const std::vector<Node*>& old, const std::vector<Step>& fresh) {
        Node* before = old.empty() ? nullptr : pred(old.front());
        Node* after = old.empty() ? nullptr : succ(old.back());
        for (Node* x : old) {
            // A step removed by a change while its own candidate is due at the same orientation:
            // two events coincide, as in process_next.
            if (x->has_ev && x->ev->c.th == now_)
                throw prs::DegenerateInput("maintained staircase of u = " + std::to_string(u_) + ": " +
                                           src_name(x->ev->c.src) + " candidate of a step removed at its orientation (" +
                                           std::to_string(now_.approx()) + ")");
            if (x->has_ev) Q_.erase(x->ev);
            for (int w : {x->a, x->b})
                if (w >= 0) --ext_count_[static_cast<size_t>(w)];
            T_.erase(x);
            delete x;
        }
        std::vector<Node*> made;
        Node* prev = before;
        for (const Step& s : fresh) {
            Node* x = new Node{s.a, s.b, s.oblique, 0, Q_.end(), false, {}};
            try {
                stats_.relabelled += insert_labelled(T_, prev, after, x);
            } catch (const std::length_error& e) {
                unexpected(e.what());
            }
            for (int w : {x->a, x->b})
                if (w >= 0) ++ext_count_[static_cast<size_t>(w)];
            made.push_back(x);
            prev = x;
        }
        for (Node* x : made) schedule(x, nullptr);
    }

    // Reschedule the first or last step after a foot changed edge.
    void refresh(Node* x) { replace({x}, {Step{x->a, x->b, x->o}}); }

    // ---- events ----
    [[noreturn]] void unexpected(const std::string& why) const {
        throw std::logic_error("choi: maintained staircase of u = " + std::to_string(u_) + " at " +
                               std::to_string(now_.approx()) + ": " + why);
    }

    bool handle_step_event(Node* x, const Cand& c) {
        switch (c.src) {
            case Merge: {  // delta(a) meets b: (a, b) and (b, c) merge into (a, c)
                Node* y = succ(x);
                if (!y) unexpected("merge without a next step");
                replace({x, y}, {Step{x->a, y->b, y->o}});
                return true;
            }
            case CList: {
                const auto& e = M_.C(x->a, x->b)[static_cast<size_t>(c.idx)];
                if (e.vertex >= 0) return on_horizontal(x, e.vertex) && split(x, e.vertex);
                return hinge_cross(x, e.edge);
            }
            case Hinge: return hinge_cross(x, x->hinge[static_cast<size_t>(c.idx)].edge);
            case VSplit: {  // eta(b) meets v on the first step: a split if v is right of the left foot
                const int v = M_.met_leftward(x->b)[static_cast<size_t>(c.idx)].v;
                return on_horizontal(x, v) && split(x, v);
            }
            case VDelta: {  // delta(a) meets w on the last step
                const int w = M_.met_downward(x->a)[static_cast<size_t>(c.idx)].v;
                if (x->o >= 0 && (w == x->o || w == P_.next(x->o))) return false;  // the hinge event
                const LocalValue W = position(w), A = position(x->a);
                const FieldValue bottom = x->o < 0 ? position(D).y : line_y_at(x->o, A.x);
                if (sgn(W.y - A.y) < 0 && sgn(W.y - bottom) > 0) unexpected("delta(a) meets a vertex inside the last step");
                return false;
            }
            case LLeft: {  // delta(eta-bar(u)) meets t
                const auto& e = M_.L_left(u_, le_)[static_cast<size_t>(c.idx)];
                const int t = e.t;
                if (x->b == t) {  // the upper tip t disappears
                    Node* y = succ(x);
                    replace({x, y}, {Step{L, y->b, y->o}});
                    return true;
                }
                // t is the lower end of the foot's edge, which is vertical now: unless t is the
                // first tip (handled above), this is the hinge event of the first step.
                if (t == P_.next(le_)) return false;
                const LocalValue Tv = position(t), Lv = position(L);
                const FieldValue bottom = x->o < 0 ? position(x->b).y : line_y_at(x->o, Lv.x);
                if (!(sgn(Tv.y - Lv.y) < 0 && sgn(Tv.y - bottom) >= 0)) return false;
                // t appears, possibly with its incoming edge as the oblique segment of (L, t).
                const int in = P_.prev(t);
                replace({x}, {Step{L, t, down_right_after(in) ? in : -1}, Step{t, x->b, x->o}});
                return true;
            }
            case LDown: {  // eta(delta-bar(u)) meets t
                const auto& e = M_.L_down(u_, de_)[static_cast<size_t>(c.idx)];
                const int t = e.t;
                if (x->a == t) {  // the lower tip t disappears
                    Node* y = pred(x);
                    replace({y, x}, {Step{y->a, D, y->o}});
                    return true;
                }
                const LocalValue Tv = position(t), Dv = position(D);
                const FieldValue left = x->o < 0 ? position(x->a).x : line_x_at(x->o, Dv.y);
                if (!(sgn(Tv.x - Dv.x) < 0 && sgn(Tv.x - left) >= 0)) return false;
                return split(x, t);
            }
        }
        unexpected("unknown step event");
    }

    // v (on the line of eta(b)) lies on the horizontal segment of step x: between eta-bar(b)
    // (on the oblique segment, type B) or the hinge (type A) and b.
    bool on_horizontal(const Node* x, int v) const {
        const LocalValue V = position(v), B = position(x->b);
        const FieldValue left = x->o < 0 ? position(x->a).x : line_x_at(x->o, B.y);
        return sgn(V.x - left) >= 0 && sgn(V.x - B.x) < 0;
    }
    // eta(b) meets v inside step (a, b): (a, v) keeps the oblique segment, (v, b) gets v's
    // outgoing edge if it runs down to the right.
    bool split(Node* x, int v) {
        replace({x}, {Step{x->a, v, x->o}, Step{v, x->b, down_right_after(v) ? v : -1}});
        return true;
    }
    // The hinge of x crosses edge e: type (A) -> (B) with e, or (B) with e -> (A).
    bool hinge_cross(Node* x, int e) {
        if (x->o < 0) {
            replace({x}, {Step{x->a, x->b, e}});
            return true;
        }
        if (x->o == e) {
            replace({x}, {Step{x->a, x->b, -1}});
            return true;
        }
        return false;
    }

    bool handle_ray_event(const Cand& c) {
        if (c.src == RayEta) {
            const int q = M_.met_leftward(u_)[static_cast<size_t>(c.idx)].v;
            Node* x = first_node();
            const bool down = edge_dir_after(q, false) < 0;
            if (x->b == q) {
                Node* y = succ(x);
                if (down) {  // q leaves the staircase; the foot moves onto q's outgoing edge
                    le_ = q;
                    replace({x, y}, {Step{L, y->b, y->o}});
                    ++stats_.eta_tip_removed;
                } else {
                    eta_jump(q, y->b, {x, y});
                }
                return true;
            }
            if (q != P_.next(le_)) unexpected("eta(u) meets a vertex that is neither the first tip nor the foot's edge end");
            if (down) {  // the foot passes onto the next edge
                le_ = q;
                refresh(x);
                ++stats_.eta_edge;
            } else {
                eta_jump(q, x->b, {x});
            }
            return true;
        }
        const int q = M_.met_downward(u_)[static_cast<size_t>(c.idx)].v;
        Node* x = last_node();
        if (q == P_.next(de_)) {
            if (edge_dir_after(q, true) > 0) {  // the foot passes onto q's outgoing edge
                de_ = q;
                if (edge_dir_after(q, false) < 0) replace({x}, {Step{x->a, q, x->o}, Step{q, D, q}});
                else refresh(x);
                ++stats_.delta_edge;
            } else {  // the ray passes q: q becomes a tip, the foot jumps farther
                const int ne = M_.edge_behind(u_, q);
                if (ne < 0) unexpected("no edge behind q in V(u)");
                de_ = ne;
                replace({x}, {Step{x->a, q, x->o}, Step{q, D, down_right_after(ne) ? ne : -1}});
                ++stats_.delta_farther;
            }
            return true;
        }
        // q is met before the foot: the foot jumps nearer, onto q's outgoing edge, and the
        // steps below eta-bar(q) are replaced (Lemma 12). If that edge descends to the right,
        // the new foot is below q and q is added as a tip with the step (q, delta-bar(u))
        // along the edge; if it rises, q stays off the staircase and one step remains.
        const LocalValue Q = position(q);
        if (!(sgn(Q.y - position(D).y) > 0)) unexpected("delta(u) meets a vertex beyond its foot");
        auto it = T_.lower_bound(HeightQuery{Q.y});
        if (it == T_.end()) unexpected("no step at the height of q");
        Node* y = *it;
        int o = -1;
        if (y->o >= 0 && sgn(Q.y - line_y_at(y->o, position(y->a).x)) < 0) o = y->o;
        std::vector<Node*> old(it, T_.end());
        de_ = q;
        if (edge_dir_after(q, false) < 0) {
            replace(old, {Step{y->a, q, o}, Step{q, D, q}});
            ++stats_.delta_nearer_tip;
        } else {
            replace(old, {Step{y->a, D, o}});
        }
        ++stats_.delta_nearer;
        return true;
    }

    // eta(u) passes the vertex q: the foot jumps farther. Construct S(q) just after the
    // event, find the step of S(q) at the height of p (the first remaining extremal vertex
    // of S(u)), and replace the steps before p by the steps of S(q) up to there (Lemma 12).
    void eta_jump(int q, int p, const std::vector<Node*>& old) {
        if (!now_.t.is_rational()) unexpected("eta ray event at an irrational angle");
        const Rational t = now_.t.rational_value();
        const auto Sq = staircase(P_, M_.V(q), q, now_.quadrant(), Infinitesimal::after(t));  // V(q) from the event map
        const int qd = now_.quadrant();
        const Infinitesimal py = p == D ? Infinitesimal::at(foot_y(de_, qd), t)
                                        : Infinitesimal::at(frac(local_lin(P_.vertex(p), qd).Y), t);
        // Extremal nodes of S(q), as staircase() defines them.
        std::vector<int> ext{0};
        for (size_t i = 1; i + 1 < Sq.nodes.size(); ++i)
            if (Sq.nodes[i].vertex >= 0) ext.push_back(static_cast<int>(i));
        ext.push_back(static_cast<int>(Sq.nodes.size()) - 1);
        std::vector<Step> fresh;
        bool joined = false;
        for (size_t k = 0; k + 1 < ext.size() && !joined; ++k) {
            const auto& top = Sq.nodes[static_cast<size_t>(ext[k])].p;
            const auto& bot = Sq.nodes[static_cast<size_t>(ext[k + 1])].p;
            if (!(sgn(top.y - py) >= 0)) unexpected("p is above S(q)");
            if (sgn(bot.y - py) >= 0) {  // the whole step is above p
                const Step& s = Sq.steps[k];
                fresh.push_back({s.a == Step::left_foot ? L : s.a, s.b, s.oblique});
                continue;
            }
            // The horizontal line through p crosses this step: on a vertical or an oblique segment.
            int o = -2;
            for (int i = ext[k] + 1; i <= ext[k + 1]; ++i) {
                const auto& A = Sq.nodes[static_cast<size_t>(i - 1)].p;
                const auto& B = Sq.nodes[static_cast<size_t>(i)].p;
                if (sgn(A.y - py) >= 0 && sgn(B.y - py) < 0) {
                    const auto kind = Sq.nodes[static_cast<size_t>(i)].incoming;
                    if (kind == Piece::Horizontal) unexpected("p's height meets a horizontal segment of S(q)");
                    o = kind == Piece::Oblique ? Sq.nodes[static_cast<size_t>(i)].edge : -1;
                    break;
                }
            }
            if (o == -2) unexpected("junction with S(q) not found");
            const Step& s = Sq.steps[k];
            fresh.push_back({s.a == Step::left_foot ? L : s.a, p, o});
            joined = true;
        }
        if (!joined) {
            // p is below delta-bar(q): S(q) ends on the oblique segment that the old step
            // into p runs along (both downward feet are on that edge). The last step of S(q)
            // continues along it down to p.
            const Step& s = Sq.steps.back();
            const int old_o = old.back()->o;
            if (s.oblique < 0 || s.oblique != old_o) unexpected("p is below S(q), and S(q) does not end on p's oblique edge");
            fresh.back() = Step{s.a == Step::left_foot ? L : s.a, p, s.oblique};
        }
        le_ = Sq.left_edge;
        stats_.steps_built_at_ray_events += static_cast<long>(fresh.size());
        ++stats_.eta_jump;
        replace(old, fresh);
    }

    const EventMap& M_;
    const prs::SimplePolygon& P_;
    int u_, n_;
    Angle start_, end_, now_;
    int le_ = -1, de_ = -1;
    TSet T_{TLess{this}};
    Queue Q_;
    long seq_ = 0;
    Stats stats_;
    std::vector<Angle> events_;
    int last_src_ = 0;  // source of the last change
    std::vector<int> ext_count_;  // steps having each vertex as an end
    mutable const Angle* eval_ = nullptr;  // orientation for queries other than now
};

}  // namespace choi
