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
#include "choi/general_position.hpp"
#include "choi/infinitesimal.hpp"
#include "choi/order_labels.hpp"
#include "choi/staircase.hpp"

#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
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
        long oblique_corrected = 0;  // a rule's oblique edge that is not there just after the event
        long hinge_ray_outside = 0;  // a hinge query whose ray leaves P at once (coincident events only)
        long coincident = 0;         // candidates popped at the orientation of a change already made
        long rebuilt = 0;            // staircases rebuilt at degenerate ray events (issue #3; 0 in general position)
        long recovered = 0;          // of which after a handler's check failed (issue #3; collinear input only)
        long hinge_cache_hits = 0;   // build_hinge (edge, chart) lists reused from an earlier build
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
        : M_(M), P_(M.polygon()), u_(u), n_(P_.size()), ext_count_(static_cast<size_t>(n_), 0),
          starts_(static_cast<size_t>(n_), nullptr), ends_(static_cast<size_t>(n_), nullptr) {
        if (!P_.is_reflex(u)) throw std::invalid_argument("choi: maintained staircase of a convex vertex");
        std::tie(start_, end_) = rotation_range(P_, u);
        if (from) {
            if (*from < start_ || !(*from < end_) || !from->t.is_rational())
                throw std::invalid_argument("choi: start outside the rotation range, or irrational");
            start_ = *from;
        }
        if (until && *until < end_) end_ = *until;
        now_ = start_;
        collinear_input_ = M_.has_collinear_triple();  // issue #3: computed once per polygon/event map
        // Initial staircase, just after the start (Lemma 12: "initially we construct S(u)").
        const auto S0 = staircase(P_, M_.V(u_), u_, start_.quadrant(), Infinitesimal::after(start_.t.rational_value()));
        le_ = S0.left_edge;
        de_ = S0.down_edge;
        std::vector<Step> init;
        for (const auto& s : S0.steps) init.push_back({s.a, s.b, s.oblique});
        // The destructor does not run if the constructor throws: free the nodes made so far
        // (review 2).
        try {
            replace({}, init);
            started_ = true;
            schedule_ray(RayEta, nullptr);
            schedule_ray(RayDelta, nullptr);
        } catch (...) {
            for (Node* x : T_) delete x;
            throw;
        }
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
    // Source (Src) of the last change. (Under general position one change happens per
    // orientation; coincident events can make several.)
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
        if (!(e.c.th == now_)) applied_here_ = 0;
        same_angle_ = e.c.th == now_ ? same_angle_ + 1 : 0;
        if (same_angle_ > 50 + 10 * n_) unexpected("candidates at one orientation do not settle");
        now_ = e.c.th;
        // Coincident events (spec/03 3.6): several candidates at one orientation, e.g. when a
        // hinge passes exactly through a vertex. They are processed one by one like any others;
        // each handler writes the staircase as it is just after now, so the order does not matter.
        if (!events_.empty() && events_.back() == now_) ++stats_.coincident;
        bool changed;
        try {
            if (e.owner) {
                e.owner->ev = Q_.end();
                e.owner->has_ev = false;
                changed = handle_step_event(e.owner, e.c);
                if (!changed) schedule(e.owner, &e.c);
            } else {
                // After a rebuild at this angle (issue #3), its other ray candidates are in it.
                changed = has_rebuilt_ && rebuilt_at_ == now_ ? false : handle_ray_event(e.c);
                schedule_ray(e.c.src, &e.c);
            }
        } catch (const std::domain_error& err) {
            if (!collinear_input_) unexpected(std::string(src_name(e.c.src)) + " event: " + err.what());
            changed = recover(e);
        } catch (const std::logic_error&) {
            // Collinear input (issue #3): a handler's check that general position guarantees
            // failed. The staircase is rebuilt exactly just after now instead. The checks fire
            // before a handler changes anything, so the tree is still consistent.
            if (!collinear_input_) throw;
            changed = recover(e);
        }
        (changed ? stats_.accepted : stats_.rejected)[e.c.src]++;
        // Coincident changes (issue #3, spec/03 3.36): after the last candidate at an orientation
        // where two or more events changed the staircase, it is rebuilt exactly for the gap that
        // follows. The handlers' rules assume coincident changes are independent; a merge and a
        // ray event at one angle broke that in general position (a lattice polygon), and
        // collinear vertices break it more often. On collinear input every orientation with two
        // or more candidates is rebuilt. Single events keep the local rules.
        if (changed) ++applied_here_;
        const bool group_ends = !(peek() && *peek() == now_);
        const bool coincident = applied_here_ >= 2 || (collinear_input_ && same_angle_ > 0);
        if (group_ends && coincident && !(has_rebuilt_ && rebuilt_at_ == now_)) {
            rebuild_after_now();
            changed = true;
        }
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
    std::optional<Step> step_starting_at(int a) const {
        const Node* x = a == L ? first_node() : starts_[static_cast<size_t>(a)];
        if (!x) return std::nullopt;
        return Step{x->a, x->b, x->o};
    }
    std::optional<Step> step_ending_at(int b) const {
        const Node* x = b == D ? last_node() : ends_[static_cast<size_t>(b)];
        if (!x) return std::nullopt;
        return Step{x->a, x->b, x->o};
    }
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
    // The step (a, b) with b_y <= y <= a_y at orientation `at` (the first from the top), by
    // binary search on T.
    std::optional<Step> step_at_height(const FieldValue& y, const Angle* at = nullptr) const {
        eval_ = at;
        auto it = T_.lower_bound(HeightQuery{y});
        std::optional<Step> out;
        // lower_bound gives b_y <= y; a height above the whole staircase has no step (review 2).
        if (it != T_.end() && sgn(position((*it)->a).y - y) >= 0) out = Step{(*it)->a, (*it)->b, (*it)->o};
        eval_ = nullptr;
        return out;
    }
    // The steps whose lower end b has lo <= b_y <= hi at orientation `at`, top to bottom, by a
    // search on T by height: O(log n + output).
    std::vector<Step> steps_with_lower_end_in(const FieldValue& lo, const FieldValue& hi, const Angle* at = nullptr) const {
        eval_ = at;
        std::vector<Step> out;
        for (auto it = T_.lower_bound(HeightQuery{hi}); it != T_.end(); ++it) {
            if (sgn(position((*it)->b).y - lo) < 0) break;
            out.push_back(Step{(*it)->a, (*it)->b, (*it)->o});
        }
        eval_ = nullptr;
        return out;
    }
    // The steps whose starting end a has lo <= a_x <= hi, in staircase order.
    std::vector<Step> steps_with_start_in_x(const FieldValue& lo, const FieldValue& hi, const Angle* at) const {
        eval_ = at;
        std::vector<Step> out;
        for (auto it = T_.lower_bound(XQuery{lo}); it != T_.end(); ++it) {
            const Node* x = *it;
            const auto a_x = position(x->a).x;
            if (a_x > hi) break;
            if (a_x >= lo) out.push_back({x->a, x->b, x->o});
        }
        eval_ = nullptr;
        return out;
    }
    // Steps removed and added since the last clear_changes() (in order of the changes).
    const std::vector<Step>& removed_steps() const { return removed_; }
    const std::vector<Step>& added_steps() const { return added_; }
    void clear_changes() {
        removed_.clear();
        added_.clear();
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
        // A ray that leaves P at once hits no edge. That happens only in a step that another
        // candidate at the same orientation is about to replace (coincident events).
        std::vector<int> edges;
        for (int e : out)
            if (e >= 0 && std::find(edges.begin(), edges.end(), e) == edges.end()) edges.push_back(e);
        stats_.hinge_ray_outside += static_cast<long>(std::count(out.begin(), out.end(), -1));
        return edges;
    }
    // The edge hit just after ref by eta(delta-bar(u)) (from_down) or by delta(eta-bar(u)).
    // It stays the same until the next entry of L(u, e) for the edge e holding that foot, or
    // the next ray event moving the foot, so the ray is shot at a rational orientation
    // before both.
    int foot_ray_edge(const Angle& ref, bool from_down) const {
        const Cand strict{ref, NumSrc, 0};
        Angle ub = end_;
        const auto& rays = from_down ? M_.met_downward(u_) : M_.met_leftward(u_);
        if (auto c = next_in(rays, from_down ? RayDelta : RayEta, &strict); c && c->th < ub) ub = c->th;
        // The edge holding the foot just after ref, from a ray shot from u itself: le_ and de_
        // can still be those before ref while a ray event at ref is pending (coincident
        // events, spec/03 3.31). Between ref and the next ray event the foot stays on it.
        const int foot_edge = [&] {
            const Angle s = angle_between(ref, ub);
            const Rational ts = s.t.rational_value();
            const auto W = world_axis(s.quadrant(), from_down ? Dir::MinusY : Dir::MinusX);
            auto ev = [&](const Poly& p) {
                Rational v = 0;
                for (auto it = p.rbegin(); it != p.rend(); ++it) v = v * ts + *it;
                return v;
            };
            // The event map's shooter is built on the stored (counterclockwise) ring: stored indices.
            const prs::Hit h = M_.ray_shooter().shoot_from_vertex(u_, prs::Point(ev(W.first), ev(W.second)));
            return h.kind == prs::Hit::Edge && sgn(h.t) > 0 ? h.index : (from_down ? de_ : le_);
        }();
        const auto& Llist = from_down ? M_.L_down(u_, foot_edge) : M_.L_left(u_, foot_edge);
        if (auto c = next_in(Llist, from_down ? LDown : LLeft, &strict); c && c->th < ub) ub = c->th;
        const Angle th = angle_between(ref, ub);
        const Rational t = th.t.rational_value();
        const int q = th.quadrant();
        auto eval = [&](const Poly& p) {
            Rational v = 0;
            for (auto it = p.rbegin(); it != p.rend(); ++it) v = v * t + *it;
            return v;
        };
        const LocalLin U = local_lin(P_.vertex(u_), q);
        const Frac f = from_down ? foot_y(foot_edge, q) : foot_x(foot_edge, q);
        const Rational fv = eval(f.N) / eval(f.D);
        const prs::Point src = from_down ? world_of(eval(U.X), fv, q, t) : world_of(fv, eval(U.Y), q, t);
        const auto W = world_axis(q, from_down ? Dir::MinusX : Dir::MinusY);
        const prs::Hit h = M_.ray_shooter().shoot(src, prs::Point(eval(W.first), eval(W.second)));
        if (h.kind != prs::Hit::Edge)
            unexpected(std::string(from_down ? "eta(delta-bar(u))" : "delta(eta-bar(u))") +
                       " does not leave through the relative interior of an edge");
        return sgn(h.t) > 0 ? h.index : -1;  // -1: it leaves P at once (see hinge_edges)
    }
    // Orientations at which the hinge of x lies on one of the edges (cubic or quartic in t).
    void build_hinge(Node* x, const std::vector<int>& edges) {
        x->hinge.clear();
        const int viewer = x->a == L && x->b == D ? u_ : (x->a == L ? x->b : x->a);
        for (int e : edges) {
            for (int q = 0; q < 4; ++q) {
                // The entries depend only on the step's ends, the edge, the chart and the feet
                // edges the ends use (u_ and the event map are fixed): computed once each.
                const std::array<int, 6> key{x->a, x->b, e, q, x->a == L ? le_ : -1, x->b == D ? de_ : -1};
                const auto [it, fresh] = hinge_cache_.try_emplace(key);
                if (!fresh) {
                    ++stats_.hinge_cache_hits;
                    x->hinge.insert(x->hinge.end(), it->second.begin(), it->second.end());
                    continue;
                }
                std::vector<HingeEntry>& found = it->second;
                const Frac X = coord(x->a, true, q), Y = coord(x->b, false, q);
                const LocalLin E1 = local_lin(P_.vertex(e), q), E2 = local_lin(P_.vertex(P_.next(e)), q);
                bool flat = false;
                const auto roots = roots_in_quadrant(corner_on_line(X, Y, E1, E2), q, &flat);
                for (const Angle& th : roots) {
                    if (hinge_ball_rejects(x, e, X, Y, th)) continue;
                    if (sign_at(X.D, th.t) == 0 || sign_at(Y.D, th.t) == 0) continue;
                    const LocalValue r{value_at(X, th.t), value_at(Y, th.t)};
                    if (!on_closed_segment(local_at(P_.vertex(e), th), local_at(P_.vertex(P_.next(e)), th), r)) continue;
                    // The feet are on their edges and the step is oriented (a upper-left of b).
                    if (!feet_on_edges(x, th)) continue;
                    const LocalValue A{value_at(coord(x->a, true, q), th.t), value_at(coord(x->a, false, q), th.t)};
                    const LocalValue B{value_at(coord(x->b, true, q), th.t), value_at(coord(x->b, false, q), th.t)};
                    if (!(sgn(A.x - B.x) < 0 && sgn(A.y - B.y) > 0)) continue;
                    if (!M_.sees_point_on_edge(viewer, e, r, th)) continue;
                    found.push_back({th, e});
                }
                x->hinge.insert(x->hinge.end(), found.begin(), found.end());
            }
        }
        std::stable_sort(x->hinge.begin(), x->hinge.end(),
                         [](const HingeEntry& a, const HingeEntry& b) { return a.th < b.th; });
    }
    // The checks of build_hinge below (corner on edge e, feet on their edges, a upper-left of
    // b) on 64-bit balls: true only if one certainly fails, so the exact checks would reject
    // too. Most roots fail one (issue #160).
    bool hinge_ball_rejects(const Node* x, int e, const Frac& X, const Frac& Y, const Angle& th) const {
        const int q = th.quadrant();
        ArbFilterFT t;
        th.t.enclosure(t.v, ArbFilterFT::prec);
        auto val = [&](const Frac& f, ArbFilterFT& out) { return eval_frac_arb(out.v, f, t.v); };
        auto lin = [&](const Poly& p) {
            ArbFilterFT out;
            eval_poly_arb(out.v, p, t.v);
            return out;
        };
        auto off_segment = [&](int s, const ArbFilterFT& cx, const ArbFilterFT& cy) {
            const LocalLin A = local_lin(P_.vertex(s), q), B = local_lin(P_.vertex(P_.next(s)), q);
            const ArbFilterFT ax = lin(A.X), ay = lin(A.Y), bx = lin(B.X), by = lin(B.Y);
            const ArbFilterFT d1 = (cx - ax) * (bx - ax) + (cy - ay) * (by - ay);
            const ArbFilterFT d2 = (cx - bx) * (ax - bx) + (cy - by) * (ay - by);
            return arb_is_negative(d1.v) || arb_is_negative(d2.v);
        };
        ArbFilterFT rx, ry;
        if (!val(X, rx) || !val(Y, ry)) return false;
        if (off_segment(e, rx, ry)) return true;
        const LocalLin U = local_lin(P_.vertex(u_), q);
        ArbFilterFT f;
        if (x->a == L && val(foot_x(le_, q), f) && off_segment(le_, f, lin(U.Y))) return true;
        if (x->b == D && val(foot_y(de_, q), f) && off_segment(de_, lin(U.X), f)) return true;
        ArbFilterFT ax, ay, bx, by;
        if (!val(coord(x->a, true, q), ax) || !val(coord(x->a, false, q), ay) || !val(coord(x->b, true, q), bx) ||
            !val(coord(x->b, false, q), by))
            return false;
        const ArbFilterFT dx = ax - bx, dy = ay - by;
        return arb_is_nonnegative(dx.v) || arb_is_nonpositive(dy.v);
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
        // A step created by a change at now also takes the candidates at now (not before the
        // rotation has started: the initial staircase is built just after the start).
        const Cand at_now{now_, -1, -1};
        if (!after && started_) after = &at_now;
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
            removed_.push_back(Step{x->a, x->b, x->o});
            if (x->has_ev) Q_.erase(x->ev);
            if (x->a >= 0) starts_[static_cast<size_t>(x->a)] = nullptr;
            if (x->b >= 0) ends_[static_cast<size_t>(x->b)] = nullptr;
            for (int w : {x->a, x->b})
                if (w >= 0) --ext_count_[static_cast<size_t>(w)];
            T_.erase(x);
            delete x;
        }
        std::vector<Node*> made;
        Node* prev = before;
        for (const Step& s : fresh) {
            const int o = s.oblique >= 0 && !oblique_after(s.a, s.b, s.oblique) ? -1 : s.oblique;
            if (o != s.oblique) ++stats_.oblique_corrected;
            Node* x = new Node{s.a, s.b, o, 0, Q_.end(), false, {}};
            try {
                try {
                    stats_.relabelled += insert_labelled(T_, prev, after, x);
                } catch (const std::length_error& e) {
                    unexpected(e.what());
                }
            } catch (...) {  // x is owned by T_ only once inserted (review 2)
                if (std::find(T_.begin(), T_.end(), x) == T_.end()) delete x;
                throw;
            }
            for (int w : {x->a, x->b})
                if (w >= 0) ++ext_count_[static_cast<size_t>(w)];
            if (x->a >= 0) starts_[static_cast<size_t>(x->a)] = x;
            if (x->b >= 0) ends_[static_cast<size_t>(x->b)] = x;
            added_.push_back(Step{x->a, x->b, x->o});
            made.push_back(x);
            prev = x;
        }
        for (Node* x : made) schedule(x, nullptr);
    }

    // The oblique edge of a new step (a, b) just after now: the first of the candidates (the
    // rule's edge first, then edges at a vertex the event adds) that is there, or -1. In
    // general position the rule's edge is always the answer; the others matter when events
    // coincide.
    int pick_oblique(int a, int b, std::initializer_list<int> candidates) const {
        for (int e : candidates)
            if (e >= 0 && oblique_after(a, b, e)) return e;
        return -1;
    }
    // Step (a, b) has an oblique segment on edge e just after now: its hinge (a_x, b_y) lies
    // strictly beyond the line of e, on the side away from P's interior (P is counterclockwise,
    // so the interior is left of e). Exact one-sided sign at now.
    // The oblique segment runs on e from below a (delta-bar(a)) to left of b (eta-bar(b)), so e
    // must also run down to the right and span both: e_1x <= a_x <= e_2x and e_2y <= b_y <= e_1y.
    bool oblique_after(int a, int b, int e) const {
        if (!down_right_after(e)) return false;
        const int q = now_.quadrant();
        const Frac X = coord(a, true, q), Y = coord(b, false, q);
        const LocalLin E1 = local_lin(P_.vertex(e), q), E2 = local_lin(P_.vertex(P_.next(e)), q);
        // corner_on_line = X.D * Y.D * cross(E2 - E1, H - E1).
        const int s = sign_after(corner_on_line(X, Y, E1, E2), now_.t) * sign_after(X.D, now_.t) * sign_after(Y.D, now_.t);
        if (s >= 0) return false;
        const auto& t = now_.t;
        return sign_after(frac_sub(X, frac(E1.X)), t) >= 0 && sign_after(frac_sub(frac(E2.X), X), t) >= 0 &&
               sign_after(frac_sub(Y, frac(E2.Y)), t) >= 0 && sign_after(frac_sub(frac(E1.Y), Y), t) >= 0;
    }
    // Reschedule the first or last step after a foot changed edge.
    void refresh(Node* x) { replace({x}, {Step{x->a, x->b, x->o}}); }

    // ---- events ----
    [[noreturn]] void unexpected(const std::string& why) const {
        throw std::logic_error("choi: maintained staircase of u = " + std::to_string(u_) + " at " +
                               std::to_string(now_.approx()) + ": " + why);
    }

    // Every step event is applied only if its change is true of the staircase just after now,
    // decided by exact one-sided signs, and it writes that state. Applying it again changes
    // nothing. So candidates at one orientation can be processed one by one in any order (the
    // paper's "one by one in the order of priority"), which matters when events coincide, as
    // when a hinge passes exactly through a vertex (spec/03 3.6).
    bool handle_step_event(Node* x, const Cand& c) {
        switch (c.src) {
            case Merge: {  // delta(a) meets b: (a, b) and (b, c) merge into (a, c) once b is left of a
                Node* y = succ(x);
                if (!y) unexpected("merge without a next step");
                if (x_after(x->b, x->a) >= 0) return false;
                replace({x, y}, {Step{x->a, y->b, pick_oblique(x->a, y->b, {y->o, x->o})}});
                return true;
            }
            case CList: {
                const auto& e = M_.C(x->a, x->b)[static_cast<size_t>(c.idx)];
                if (e.vertex >= 0) return inside_after(x, e.vertex) && split(x, e.vertex);
                return hinge_cross(x, e.edge);
            }
            case Hinge: return hinge_cross(x, x->hinge[static_cast<size_t>(c.idx)].edge);
            case VSplit: {  // eta(b) meets v on the first step
                const int v = M_.met_leftward(x->b)[static_cast<size_t>(c.idx)].v;
                return inside_after(x, v) && split(x, v);
            }
            case VDelta: {  // delta(a) meets w on the last step: never a change (spec/03 3.6)
                const int w = M_.met_downward(x->a)[static_cast<size_t>(c.idx)].v;
                if (inside_after(x, w)) unexpected("delta(a) meets a vertex inside the last step");
                return false;
            }
            case LLeft: {  // delta(eta-bar(u)) meets t
                const int t = M_.L_left(u_, le_)[static_cast<size_t>(c.idx)].t;
                if (x->b == t) {  // the first tip leaves once it is left of the foot
                    if (x_after(t, L) >= 0) return false;
                    Node* y = succ(x);
                    replace({x, y}, {Step{L, y->b, pick_oblique(L, y->b, {y->o, x->o})}});
                    return true;
                }
                if (!inside_after(x, t)) return false;
                // t appears, possibly with its incoming edge as the oblique segment of (L, t).
                const int in = P_.prev(t);
                replace({x}, {Step{L, t, pick_oblique(L, t, {in, x->o})}, Step{t, x->b, pick_oblique(t, x->b, {x->o, t})}});
                return true;
            }
            case LDown: {  // eta(delta-bar(u)) meets t
                const int t = M_.L_down(u_, de_)[static_cast<size_t>(c.idx)].t;
                if (x->a == t) {  // the last tip leaves once it is below the foot
                    if (y_after(t, D) >= 0) return false;
                    Node* y = pred(x);
                    replace({y, x}, {Step{y->a, D, pick_oblique(y->a, D, {y->o, x->o})}});
                    return true;
                }
                return inside_after(x, t) && split(x, t);
            }
        }
        unexpected("unknown step event");
    }

    // ---- signs just after now ----
    static Frac frac_sub(const Frac& a, const Frac& b) { return {a.N * b.D - b.N * a.D, a.D * b.D}; }
    int x_after(int v, int w) const {
        const int q = now_.quadrant();
        return sign_after(frac_sub(coord(v, true, q), coord(w, true, q)), now_.t);
    }
    int y_after(int v, int w) const {
        const int q = now_.quadrant();
        return sign_after(frac_sub(coord(v, false, q), coord(w, false, q)), now_.t);
    }
    // Side of the extremal point w (vertex, L or D) of the line of edge e just after now: > 0 on
    // the side of P's interior (P is counterclockwise).
    int side_after(int e, int w) const {
        const int q = now_.quadrant();
        const Frac X = coord(w, true, q), Y = coord(w, false, q);
        const LocalLin E1 = local_lin(P_.vertex(e), q), E2 = local_lin(P_.vertex(P_.next(e)), q);
        return sign_after(corner_on_line(X, Y, E1, E2), now_.t) * sign_after(X.D, now_.t) * sign_after(Y.D, now_.t);
    }
    // Vertex v lies strictly inside the region of step x just after now: right of a (and on
    // the inner side of the oblique edge for a type (B) step), left of b, between their
    // heights, and not on the staircase already. Such a vertex becomes a tip.
    bool inside_after(const Node* x, int v) const {
        if (v == x->a || v == x->b || is_extremal(v)) return false;
        if (!(x_after(v, x->a) > 0 && x_after(v, x->b) < 0 && y_after(v, x->a) < 0 && y_after(v, x->b) > 0))
            return false;
        // An endpoint of the oblique edge lies on its line at every orientation: it is on the
        // staircase's oblique segment, the boundary of the region.
        return x->o < 0 || v == x->o || v == P_.next(x->o) || side_after(x->o, v) > 0;
    }
    // A vertex v inside step (a, b): (a, v) keeps the oblique segment, (v, b) gets v's outgoing
    // edge if it runs down to the right (replace keeps an oblique edge only if it is there).
    bool split(Node* x, int v) {
        replace({x}, {Step{x->a, v, pick_oblique(x->a, v, {x->o, P_.prev(v)})}, Step{v, x->b, pick_oblique(v, x->b, {v, x->o})}});
        return true;
    }
    // The hinge of x reaches edge e: the step takes the type it has just after now.
    bool hinge_cross(Node* x, int e) {
        const int o = oblique_after(x->a, x->b, e) ? e : (x->o == e ? -1 : x->o);
        if (o == x->o) return false;
        replace({x}, {Step{x->a, x->b, o}});
        return true;
    }

    bool handle_ray_event(const Cand& c) {
        // A ray from u through q and another vertex at once (u, q and that vertex collinear,
        // issue #3): the local rules assume one vertex per ray and can leave a wrong staircase
        // without failing a check, so the staircase is rebuilt just after the event instead.
        {
            const int qv = (c.src == RayEta ? M_.met_leftward(u_) : M_.met_downward(u_))[static_cast<size_t>(c.idx)].v;
            if (collinear_with_u(qv)) return rebuild_after_now();
        }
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
            if (q != P_.next(le_)) return rebuild_after_now();  // collinear vertices on the ray (issue #3)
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
                if (ne < 0) return rebuild_after_now();  // a vertex behind q on the ray (issue #3)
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
        if (!(sgn(Q.y - position(D).y) > 0)) return rebuild_after_now();  // collinear vertices on the ray (issue #3)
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

    // Issue #3: a ray event whose local update meets several vertices on the ray at once
    // (collinear input; unreachable in general position) rebuilds the staircase just after now
    // from scratch, as the constructor does at the start: the infinitesimal after the
    // event's (rational) angle resolves the coincidence. O(n), at such events only. The other
    // ray candidates at this angle are then skipped (the rebuilt staircase includes them).
    // After a handler's check failed on collinear input: rebuild, and keep the ray queue going.
    template <class Entry>
    bool recover(const Entry& e) {
        ++stats_.recovered;
        rebuild_after_now();
        if (!e.owner) schedule_ray(e.c.src, &e.c);
        return true;
    }
    // The first queued candidate strictly after now, if before the end.
    std::optional<Angle> peek_after_now() const {
        for (auto it = Q_.begin(); it != Q_.end(); ++it)
            if (now_ < it->c.th) return it->c.th < end_ ? std::optional<Angle>(it->c.th) : std::nullopt;
        return std::nullopt;
    }
    // Whether another vertex lies on the line through u and q (exact; O(n), cached per q).
    bool collinear_with_u(int q) const {
        if (!collinear_input_) return false;
        if (collinear_.empty()) collinear_.assign(static_cast<size_t>(n_), CollinearState::Unknown);
        CollinearState& c = collinear_[static_cast<size_t>(q)];
        if (c == CollinearState::Unknown) {
            c = CollinearState::No;
            for (int w = 0; w < n_ && c == CollinearState::No; ++w)
                if (w != u_ && w != q && prs::orient(P_.vertex(u_), P_.vertex(q), P_.vertex(w)) == 0)
                    c = CollinearState::Yes;
        }
        return c == CollinearState::Yes;
    }
    // The staircase is constant on the open gap after now (up to the next queued candidate), so
    // it is built exactly at a rational orientation inside that gap; this also works when now
    // is irrational.
    bool rebuild_after_now() {
        const auto nx = peek_after_now();
        const Angle until = nx ? *nx : end_;
        if (!(now_ < until)) return true;  // the rotation ends here: no gap to rebuild for
        // Just after now: exactly, by an infinitesimal after a rational now (no event can lie
        // in between); for an irrational now, at a rational inside the gap up to the next
        // queued candidate.
        const Angle s = angle_between(now_, until);
        if (!now_.t.is_rational() && !s.t.is_rational()) unexpected("no rational orientation after a degenerate event");
        std::vector<Step> fresh;
        auto take = [&](const auto& S) {
            le_ = S.left_edge;
            de_ = S.down_edge;
            for (const auto& st : S.steps) fresh.push_back({st.a, st.b, st.oblique});
        };
        if (now_.t.is_rational())
            take(staircase(P_, M_.V(u_), u_, now_.quadrant(), Infinitesimal::after(now_.t.rational_value())));
        else
            take(staircase(P_, M_.V(u_), u_, s.quadrant(), s.t.rational_value()));
        const std::vector<Node*> old(T_.begin(), T_.end());
        replace(old, fresh);
        ++stats_.rebuilt;
        rebuilt_at_ = now_;
        has_rebuilt_ = true;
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
    std::map<std::array<int, 6>, std::vector<HingeEntry>> hinge_cache_;  // see build_hinge
    TSet T_{TLess{this}};
    Queue Q_;
    long seq_ = 0;
    Stats stats_;
    std::vector<Angle> events_;
    std::vector<Step> removed_, added_;  // change log for clients (cleared by them)
    int last_src_ = 0;  // source of the last change
    bool started_ = false;  // the initial staircase is built
    bool collinear_input_ = false;  // P has three collinear vertices (issue #3)
    long applied_here_ = 0;         // changes applied at the current orientation
    enum class CollinearState : std::uint8_t { Unknown, No, Yes };
    mutable std::vector<CollinearState> collinear_;  // per vertex q: u, q and another vertex collinear
    Angle rebuilt_at_;      // the last rebuild (issue #3), if has_rebuilt_
    bool has_rebuilt_ = false;
    long same_angle_ = 0;   // candidates popped at the current orientation so far
    std::vector<int> ext_count_;  // steps having each vertex as an end
    std::vector<Node*> starts_, ends_;
    mutable const Angle* eval_ = nullptr;  // orientation for queries other than now
};

}  // namespace choi
