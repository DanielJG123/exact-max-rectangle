#pragma once

#include "choi/double_staircase.hpp"

#include <array>
#include <chrono>

namespace choi {

// Optional counters for the assembly experiment. A candidate can be reached by
// several sources at one angle, so those source counts need not sum to the work done.
enum UpdateSource { LowStep, RightStep, PoppedPair, ConditionCut, UpdateSourceCount };

struct SweepStats {
    size_t rotations = 0, events = 0, generated = 0, evaluations = 0, anchor_fanout = 0;
    std::array<size_t, UpdateSourceCount> updates{};
    // Structural updates only. Initial families are included in generated.
    size_t batches = 0, peak_generated = 0;
    size_t scanned_steps = 0, peak_scanned = 0, pair_attempts = 0, peak_pairs = 0;
    size_t live_dropped = 0;  // E: registered pairs dropped at invalidations (issue #43)
    size_t full_ray_scans = 0, full_other_scans = 0;
    size_t root_calls = 0, roots = 0;
    double root_seconds = 0, sign_seconds = 0, maxima_seconds = 0;

    void record_rotation(const DoubleStaircase& ds) {
        ++rotations;
        const auto& s = ds.stats();
        events += s.low_events + s.right_events + s.pair_candidates;
    }
};

class SweepTimer {
   public:
    explicit SweepTimer(double* seconds) : seconds_(seconds) {
        if (seconds_) start_ = Clock::now();
    }
    ~SweepTimer() {
        if (seconds_) *seconds_ += std::chrono::duration<double>(Clock::now() - start_).count();
    }

   private:
    using Clock = std::chrono::steady_clock;
    double* seconds_;
    Clock::time_point start_;
};

inline std::vector<RealRoot> isolate_condition_roots(const Poly& p, SweepStats* stats) {
    if (!stats) return RealRoot::real_roots(p);
    SweepTimer timer(&stats->root_seconds);
    auto roots = RealRoot::real_roots(p);
    ++stats->root_calls;
    stats->roots += roots.size();
    return roots;
}

inline std::vector<Angle> isolate_condition_angles(const Poly& p, int q, SweepStats* stats) {
    if (!stats) return roots_in_quadrant(p, q);
    const Poly g = trim(p);
    std::vector<Angle> out;
    if (g.size() >= 2)
        for (auto& r : isolate_condition_roots(g, stats))
            if (r >= RealRoot(Rational(0))) out.emplace_back(q, std::move(r));
    return out;
}

}  // namespace choi
