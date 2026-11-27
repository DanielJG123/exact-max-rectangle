// The double staircase of a reflex vertex u (Section 4.3): S_theta(u) and
// S_{theta+pi/2}(u), maintained together over the interval I of orientations in which
// the horizontal line through u is locally tangent to the boundary of P at u.
//
// In the axes C_theta, S_theta(u) is the staircase in the lower-left quadrant at u and
// S_{theta+pi/2}(u) the one in the lower-right quadrant (in C_{theta+pi/2} it is the
// lower-left one; its x-axis is C_theta's y-axis and its y-axis is C_theta's -x axis).
// I is where both are defined: it starts with S_theta(u)'s range and ends a quarter turn
// before it ends.
//
// The event queue of u holds the staircase events of both staircases (step, ray and
// shift events, Lemma 12) and the double staircase events, the orientations at which two
// vertices of V(u) are aligned horizontally; those are put in the queue at the start
// ("we initialize Q with the latter type events"). A double staircase event is real when
// one of the two vertices is a tip of S_theta(u) and the other a tip of
// S_{theta+pi/2}(u): a tip of S_theta(u) is then aligned horizontally with a tip of the
// other staircase. The queue is the union, ordered by orientation, of the queues of the
// two maintained staircases and the sorted list of double staircase events.
//
// f(t) (Section 4.4) is the upper tip of the step of S_{theta+pi/2}(u) aligned
// horizontally with t, found by binary search on that staircase's tree and not stored.
#pragma once

#include "choi/maintained_staircase.hpp"

#include <memory>

namespace choi {

class DoubleStaircase {
   public:
    using MS = MaintainedStaircase;
    struct PairEvent {  // a real double staircase event
        Angle th;
        int low_tip;    // tip of S_theta(u)
        int right_tip;  // tip of S_{theta+pi/2}(u)
    };
    struct Stats {
        long low_events = 0, right_events = 0, pair_candidates = 0, pair_events = 0;
    };

    // The interval I, or nothing if it is empty.
    static std::optional<std::pair<Angle, Angle>> tangent_range(const prs::SimplePolygon& P, int u) {
        const auto [s, e] = MS::rotation_range(P, u);
        const Angle last(e.q - 1, e.t);  // a quarter turn before the end of S_theta(u)'s range
        if (!(s < last)) return std::nullopt;
        return std::make_pair(s, last);
    }

    DoubleStaircase(const EventMap& M, int u) : M_(M), P_(M.polygon()), u_(u) {
        const auto I = tangent_range(P_, u);
        if (!I) throw std::invalid_argument("choi: empty tangent interval");
        start_ = I->first;
        end_ = I->second;
        now_ = start_;
        low_ = std::make_unique<MS>(M, u, &start_, &end_);
        const Angle s2 = to_right(start_), e2 = to_right(end_);
        right_ = std::make_unique<MS>(M, u, &s2, &e2);
        // Double staircase events: pairs of vertices of V(u) aligned horizontally.
        std::vector<int> vis;
        for (int v = 0; v < P_.size(); ++v)
            if (v != u && M.sees_vertex(u, v)) vis.push_back(v);
        for (size_t i = 0; i < vis.size(); ++i)
            for (size_t j = i + 1; j < vis.size(); ++j)
                for (Dir d : {Dir::PlusX, Dir::MinusX}) {
                    const Angle a = alignment_angle(P_.vertex(vis[i]), P_.vertex(vis[j]), d);
                    for (int k = 0; k <= 2; ++k) {
                        const Angle b = a.shifted(start_.q / 4 - 1 + k);
                        if (start_ < b && b < end_) pairs_.push_back({b, vis[i], vis[j]});
                    }
                }
        std::stable_sort(pairs_.begin(), pairs_.end(), [](const PairEvent& x, const PairEvent& y) { return x.th < y.th; });
    }

    const Angle& start() const { return start_; }
    const Angle& end() const { return end_; }
    const Angle& now() const { return now_; }
    int u() const { return u_; }
    const MS& low() const { return *low_; }    // S_theta(u)
    const MS& right() const { return *right_; }  // S_{theta+pi/2}(u), in its own axes
    const std::vector<PairEvent>& pair_events() const { return found_; }
    const Stats& stats() const { return stats_; }
    long queued_pair_candidates() const { return static_cast<long>(pairs_.size()); }

    // Orientation of the next event in the queue of u, if before the end of I.
    std::optional<Angle> peek() const {
        std::optional<Angle> best = low_->peek();
        if (auto r = right_->peek()) {
            const Angle a = to_low(*r);
            if (!best || a < *best) best = a;
        }
        if (next_pair_ < pairs_.size() && (!best || pairs_[next_pair_].th < *best)) best = pairs_[next_pair_].th;
        if (best && !(*best < end_)) return std::nullopt;
        return best;
    }
    bool process_next() {
        const auto a = peek();
        if (!a) return false;
        now_ = *a;
        if (auto l = low_->peek(); l && *l == now_) {
            low_->process_next();
            ++stats_.low_events;
            return true;
        }
        if (auto r = right_->peek(); r && to_low(*r) == now_) {
            right_->process_next();
            ++stats_.right_events;
            return true;
        }
        const PairEvent& e = pairs_[next_pair_++];
        ++stats_.pair_candidates;
        popped_pairs_.emplace_back(e.low_tip, e.right_tip);
        auto tip = [&](const MS& S, int v) { return P_.is_reflex(v) && S.is_extremal(v); };
        if (tip(*low_, e.low_tip) && tip(*right_, e.right_tip)) {
            found_.push_back({now_, e.low_tip, e.right_tip});
            ++stats_.pair_events;
        } else if (tip(*low_, e.right_tip) && tip(*right_, e.low_tip)) {
            found_.push_back({now_, e.right_tip, e.low_tip});
            ++stats_.pair_events;
        }
        return true;
    }
    // Process every event at an orientation < th.
    void advance_to(const Angle& th) {
        while (auto p = peek()) {
            if (!(*p < th)) break;
            process_next();
        }
    }

    // f(t) at orientation `at` (no event between the last processed one and `at`): the
    // upper tip of the step of S_{theta+pi/2}(u) aligned horizontally with t, i.e. the
    // step (a', b') with a'_x' <= t_y < b'_x' in that staircase's axes (x' is C_theta's
    // y). Returns the upper end b' (a vertex, or MS::D for the foot of the rightward
    // ray), or nothing if t is not at the height of S_{theta+pi/2}(u).
    std::optional<int> f(int t, const Angle& at) const {
        const Angle a2 = to_right(at);
        const FieldValue y = local_at(P_.vertex(t), at).y;
        const auto s = right_->step_at_x(y, &a2);
        if (!s) return std::nullopt;
        return s->b;
    }

    // Change logs since the last clear_changes(): steps removed and added on either staircase
    // (MaintainedStaircase::removed_steps and added_steps), and the pairs of vertices whose
    // horizontal alignment was popped (every candidate, real or not).
    const std::vector<std::pair<int, int>>& popped_pairs() const { return popped_pairs_; }
    bool has_step_changes() const {
        return !low_->removed_steps().empty() || !low_->added_steps().empty() ||
               !right_->removed_steps().empty() || !right_->added_steps().empty();
    }
    // With fixed steps, a horizontal alignment can change which opposite step
    // holds a contact's height only if both vertices are extremal on opposite sides.
    bool is_cross_alignment(int a, int b) const {
        return (low_->is_extremal(a) && right_->is_extremal(b)) ||
               (low_->is_extremal(b) && right_->is_extremal(a));
    }
    bool has_cross_alignment() const {
        return std::any_of(popped_pairs_.begin(), popped_pairs_.end(), [&](const auto& pair) {
            return is_cross_alignment(pair.first, pair.second);
        });
    }
    void clear_changes() {
        low_->clear_changes();
        right_->clear_changes();
        popped_pairs_.clear();
    }

    static Angle to_right(const Angle& a) { return Angle(a.q + 1, a.t); }
    static Angle to_low(const Angle& a) { return Angle(a.q - 1, a.t); }

   private:
    const EventMap& M_;
    const prs::SimplePolygon& P_;
    int u_;
    Angle start_, end_, now_;
    std::unique_ptr<MS> low_, right_;
    std::vector<PairEvent> pairs_;  // candidates, sorted
    size_t next_pair_ = 0;
    std::vector<PairEvent> found_;
    std::vector<std::pair<int, int>> popped_pairs_;
    Stats stats_;
};

}  // namespace choi
