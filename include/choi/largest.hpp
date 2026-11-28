// The largest rectangle of each type A to F, and the largest rectangle in P (spec/03 3.14,
// 3.21, and spec/06 6.2).
//
//   const prs::SimplePolygon P(ring);        // simple, no three vertices collinear
//   const auto r = choi::largest_rectangle(P);
//   r->area;                                 // exact (a real algebraic number)
//   r->corners[i].first, r->corners[i].second;  // exact corner coordinates, counterclockwise
//   r->type;                                 // "A", "B1", ..., "F" (the paper's classification)
//
// Types B2, B3 and C are also run on the mirror image of P, for their mirror placements
// (spec/03 3.10); their rectangles are mapped back to P. Every reflex vertex u with a nonempty
// interval I is taken as the top side contact; for types A to E that covers every placement
// up to the quarter turns the reference tests use.
#pragma once

#include "choi/mirror.hpp"
#include "choi/parallel.hpp"
#include "choi/type_a.hpp"
#include "choi/type_b.hpp"
#include "choi/type_b3.hpp"
#include "choi/type_cd.hpp"
#include "choi/type_f.hpp"

#include <chrono>
#include <cmath>
#include <functional>
#include <map>
#include <optional>
#include <string>

namespace choi {

struct Rectangle {
    std::string type;
    RealRoot area;
    // In P's coordinates, counterclockwise, exact.
    std::array<std::pair<RealRoot, RealRoot>, 4> corners;
    // The direction of the side from corner 0 to corner 1, in radians in [0, pi/2) (approximate).
    double angle() const {
        const double dx = corners[1].first.approx() - corners[0].first.approx();
        const double dy = corners[1].second.approx() - corners[0].second.approx();
        double a = std::atan2(dy, dx);
        const double q = 1.5707963267948966;
        while (a < 0) a += q;
        while (a >= q) a -= q;
        return a;
    }
};

namespace largest_detail {

// Corners in world coordinates of the box [L, R] x [B, T] in the axes at th, counterclockwise
// from the box's bottom-left; for a rectangle found on the mirror image (x -> -x), mapped back
// and reordered to stay counterclockwise.
inline std::array<std::pair<RealRoot, RealRoot>, 4> corners(const Angle& th, const std::array<FieldValue, 4>& box,
                                                            bool mirrored) {
    const FieldValue tf = FieldValue::generator(th.t), s = FieldValue(1) + tf * tf;
    const int q = th.quadrant();
    auto world = [&](const FieldValue& X, const FieldValue& Y) {
        FieldValue x = (X - tf * Y) / s, y = (Y + tf * X) / s;
        for (int i = 0; i < q; ++i) {
            FieldValue nx = -y;
            y = x;
            x = nx;
        }
        if (mirrored) x = -x;
        return std::make_pair(x.to_root(), y.to_root());
    };
    const auto& [L, B, R, T] = box;
    std::array<std::pair<RealRoot, RealRoot>, 4> c{world(L, B), world(R, B), world(R, T), world(L, T)};
    if (mirrored) std::swap(c[1], c[3]);
    return c;
}

class Best {
   public:
    // Keeps the first rectangle of the largest area per type; corners are computed only for
    // a new best.
    void offer(const std::string& type, const RealRoot& area,
               const std::function<std::array<std::pair<RealRoot, RealRoot>, 4>()>& corners) {
        auto it = best_.find(type);
        if (it != best_.end() && !(area > it->second.area)) return;
        best_[type] = Rectangle{type, area, corners()};
    }
    const std::map<std::string, Rectangle>& get() const { return best_; }

   private:
    std::map<std::string, Rectangle> best_;
};

// Adds the seconds spent in a scope to (*seconds)[key], if seconds is given.
class ScopeTimer {
   public:
    ScopeTimer(std::map<std::string, double>* seconds, std::string key)
        : seconds_(seconds), key_(std::move(key)), start_(std::chrono::steady_clock::now()) {}
    ~ScopeTimer() {
        if (seconds_)
            (*seconds_)[key_] += std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
    }

   private:
    std::map<std::string, double>* seconds_;
    std::string key_;
    std::chrono::steady_clock::time_point start_;
};

}  // namespace largest_detail

// The largest rectangle of each type in {"A", "B1", "B2", "B3", "C", "D", "E", "F"}
// (absent: no rectangle of that type). With `seconds`, the time spent per type is added to
// it, and the shared preprocessing (ray shooters, event maps, the mirror image) under "setup".
inline std::map<std::string, Rectangle> largest_rectangles_by_type(const prs::SimplePolygon& P,
                                                                   std::map<std::string, double>* seconds = nullptr) {
    using largest_detail::corners;
    using Timer = largest_detail::ScopeTimer;
    largest_detail::Best best;
    {
        prs::Options opt;
        opt.check_simple = false;
        std::optional<Timer> setup(std::in_place, seconds, "setup");
        const prs::RayShooter R(P.vertices(), opt);
        setup.reset();
        {
            const Timer ta(seconds, "A");
            const auto A = type_a(R);
            for (const auto& sq : A.squares)
                best.offer("A", RealRoot(sq.area), [&] {
                    std::array<std::pair<RealRoot, RealRoot>, 4> c;
                    for (int i = 0; i < 4; ++i) c[i] = {RealRoot(sq.corner[i].x), RealRoot(sq.corner[i].y)};
                    return c;
                });
        }
        const Timer tf(seconds, "F");
        TypeF f(R);
        for (const auto& m : f.run())
            best.offer("F", m.area, [&] {
                const auto r = f.rect(m.Z, m.th.quadrant());
                return corners(m.th, {value_at(r.L, m.th.t), value_at(r.B, m.th.t), value_at(r.R, m.th.t), value_at(r.T, m.th.t)},
                               false);
            });
    }
    std::optional<Timer> setup(std::in_place, seconds, "setup");
    const Mirror Mi(P);
    setup.reset();
    for (const prs::SimplePolygon* Q : {&P, &Mi.polygon()}) {
        const bool mirror = Q != &P;
        setup.emplace(seconds, "setup");
        const EventMap M(*Q);
        setup.reset();
        for (int u = 0; u < Q->size(); ++u) {
            if (!Q->is_reflex(u) || !DoubleStaircase::tangent_range(*Q, u)) continue;
            auto offer_all = [&](const std::string& type, const auto& maxima) {
                for (const auto& m : maxima) best.offer(type, m.area, [&] { return corners(m.th, m.box, mirror); });
            };
            // Each solver in its own scope, timed. (Named objects: a range-for over a
            // temporary's maxima() would dangle.)
            if (!mirror) {
                {
                    const Timer t(seconds, "B1");
                    const TypeB1 b1(M, u);
                    offer_all("B1", b1.maxima());
                }
                {
                    const Timer t(seconds, "D");
                    const TypeD d(M, u);
                    offer_all("D", d.maxima());
                }
                {
                    const Timer t(seconds, "E");
                    const TypeE e(M, u);
                    offer_all("E", e.maxima());
                }
            }
            {
                const Timer t(seconds, "B2");
                const TypeB2 b2(M, u);
                offer_all("B2", b2.maxima());
            }
            {
                const Timer t(seconds, "B3");
                const TypeB3 b3(M, u);
                offer_all("B3", b3.maxima());
            }
            {
                const Timer t(seconds, "C");
                const TypeC c(M, u);
                offer_all("C", c.maxima());
            }
        }
    }
    return best.get();
}

// The largest rectangle in P (of the first type in the order A, B1, ..., F among those that
// reach the largest area), or nothing if P contains none of these types.
inline std::optional<Rectangle> largest_rectangle(const prs::SimplePolygon& P) {
    std::optional<Rectangle> out;
    for (const auto& [type, r] : largest_rectangles_by_type(P))
        if (!out || r.area > out->area) out = r;
    return out;
}

// Keeps the larger area per type (for experiments that run the solvers themselves).
inline void keep_best(std::map<std::string, RealRoot>& best, const std::string& type, const RealRoot& a) {
    auto it = best.find(type);
    if (it == best.end() || a > it->second) best[type] = a;
}

// Largest area per type (as largest_rectangles_by_type, areas only).
inline std::map<std::string, RealRoot> largest_by_type(const prs::SimplePolygon& P) {
    std::map<std::string, RealRoot> out;
    for (const auto& [type, r] : largest_rectangles_by_type(P)) out.emplace(type, r.area);
    return out;
}

// The largest rectangle in P, by the pruned solver (spec/08). The area is always that of
// largest_rectangle(P). The type follows the same rule: the first type in the order A, B1,
// ..., F among those that reach the largest area.
// - Types A to E run first, B2, C, D and E on one shared rotation per top vertex.
// - Their running best is published as the area floor (area_bounds.hpp). The solvers skip
//   work whose area is provably below it; equal areas are kept.
// - Type F runs last, pruned by that floor (TypeF::run with a lower bound).
// On an exact tie within one type, the rectangle returned may differ from
// largest_rectangle's, because the pruned run visits candidates in another order (issue #6
// defines a canonical order). experiment_largest compares the two with
// CHOI_LARGEST_MODE=check.
struct LargestStats {
    long f_evaluated = 0, f_pruned = 0;
    // Wall time of each stage: ray shooter, mirror image and event maps; types A to E; type F,
    // split into its candidate generation and its evaluation. With several threads F's
    // generation runs during types A to E (and is included in a_to_e_seconds as well).
    double setup_seconds = 0, a_to_e_seconds = 0, f_generate_seconds = 0, f_evaluate_seconds = 0;
};
// threads: how many threads to use (1, the default: the calling thread only; 0: all hardware
// threads). The result is the same for every value (spec/03 3.22): the solvers' results are
// combined in the serial order, and pruning only ever removes areas strictly below one
// already found. Only LargestStats (how much was pruned) can differ.
inline std::optional<Rectangle> largest(const prs::SimplePolygon& P, LargestStats* stats = nullptr, int threads = 1) {
    using largest_detail::corners;
    using Corners = std::array<std::pair<RealRoot, RealRoot>, 4>;
    threads = resolve_threads(threads);
    using Clock = std::chrono::steady_clock;
    auto since = [](Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); };
    const auto t_setup = Clock::now();
    // A rectangle found by one solver; its corners are computed only for the final answer.
    struct Found {
        std::string type;
        RealRoot area;
        std::function<Corners()> corners;
    };
    const AreaFloorScope floor_scope(nullptr);
    Incumbent incumbent;
    prs::Options opt;
    opt.check_simple = false;
    const prs::RayShooter R(P.vertices(), opt);
    std::vector<Found> found_a;
    {
        const auto A = type_a(R);
        for (const auto& sq : A.squares) {
            Corners c;
            for (int i = 0; i < 4; ++i) c[i] = {RealRoot(sq.corner[i].x), RealRoot(sq.corner[i].y)};
            found_a.push_back({"A", RealRoot(sq.area), [c] { return c; }});
            incumbent.offer(found_a.back().area);
        }
    }
    // The event maps of P and of its mirror image, each built on all threads.
    const Mirror Mi(P);
    const prs::SimplePolygon* passes[2] = {&P, &Mi.polygon()};
    std::optional<EventMap> maps[2];
    for (int i = 0; i < 2; ++i) maps[i].emplace(*passes[i], threads);
    const double setup_s = since(t_setup);
    const auto t_tasks = Clock::now();
    // Tasks, in the serial order: per pass and top vertex u, B1 (P only), then B2, C, D, E
    // (D and E on P only) on one rotation of u's double staircase, then B3.
    enum class Kind { B1, Shared, B3 };
    struct Task {
        int pass, u;
        Kind kind;
    };
    std::vector<Task> tasks;
    for (int pass = 0; pass < 2; ++pass) {
        const prs::SimplePolygon& Q = *passes[pass];
        for (int u = 0; u < Q.size(); ++u) {
            if (!Q.is_reflex(u) || !DoubleStaircase::tangent_range(Q, u)) continue;
            if (pass == 0) tasks.push_back({pass, u, Kind::B1});
            tasks.push_back({pass, u, Kind::Shared});
            tasks.push_back({pass, u, Kind::B3});
        }
    }
    struct View {  // a worker's copy of the running best, published as its area floor
        std::optional<RealRoot> best;
        unsigned seen = 0;
    };
    std::vector<View> views(static_cast<size_t>(threads));
    std::vector<std::vector<Found>> found(tasks.size());
    // Type F's DSs are generated meanwhile, as one more item; they need no running best.
    TypeF f(R);
    // Order of execution (not of combination): with several threads the costly shared
    // rotations start first, then B3, then B1, and F's generation first of all; one thread
    // keeps the serial order (and so the serial run's pruning).
    std::vector<size_t> exec;
    const size_t f_item = tasks.size();
    if (threads == 1) {
        for (size_t i = 0; i < tasks.size(); ++i) exec.push_back(i);
    } else {
        exec.push_back(f_item);
        for (Kind k : {Kind::Shared, Kind::B3, Kind::B1})
            for (size_t i = 0; i < tasks.size(); ++i)
                if (tasks[i].kind == k) exec.push_back(i);
    }
    parallel_for(exec.size(), threads, [&](size_t x, int w) {
        const size_t i = exec[x];
        if (i == f_item) {
            f.prepare();
            return;
        }
        View& v = views[static_cast<size_t>(w)];
        incumbent.refresh(v.best, v.seen);
        const AreaFloorScope task_floor(v.best ? &*v.best : nullptr);
        const Task& task = tasks[i];
        const prs::SimplePolygon& Q = *passes[task.pass];
        const EventMap& M = *maps[task.pass];
        const bool mirror = task.pass == 1;
        auto offer_all = [&](const std::string& type, const auto& maxima) {
            for (const auto& m : maxima) {
                found[i].push_back({type, m.area, [th = m.th, box = m.box, mirror] { return corners(th, box, mirror); }});
                if (!v.best || m.area > *v.best) {  // raise this worker's floor, and the shared best
                    incumbent.offer(m.area);
                    v.best = m.area;
                    area_floor() = &*v.best;
                }
            }
        };
        switch (task.kind) {
            case Kind::B1: {
                const TypeB1 b1(M, task.u);
                offer_all("B1", b1.maxima());
                break;
            }
            case Kind::Shared: {
                TypeB2 b2(Q, task.u, DeferredFamilies{});
                TypeC c(Q, task.u, DeferredFamilies{});
                TypeD d(Q, task.u, DeferredFamilies{});
                TypeE e(Q, task.u, DeferredFamilies{});
                std::vector<std::pair<FamilyEngine::Generator, FamilyEngine::Updater>> parts{
                    {b2.generator(), b2.updater()}, {c.generator(), c.updater()}};
                if (!mirror) {
                    parts.emplace_back(d.generator(), d.updater());
                    parts.emplace_back(e.generator(), e.updater());
                }
                const auto outs = FamilyEngine::run_shared(M, task.u, parts);
                offer_all("B2", outs[0]);
                offer_all("C", c.accept(M, outs[1]));
                if (!mirror) {
                    offer_all("D", outs[2]);
                    offer_all("E", outs[3]);
                }
                break;
            }
            case Kind::B3: {
                const TypeB3 b3(M, task.u);
                offer_all("B3", b3.maxima());
                break;
            }
        }
    });
    const double tasks_s = since(t_tasks);
    // Combine in the serial order: a larger area, or an equal area of an earlier type,
    // replaces the best.
    const Found* best = nullptr;
    auto consider = [&](const Found& f) {
        if (best) {
            const int c = compare(f.area, best->area);
            if (c < 0 || (c == 0 && !(f.type < best->type))) return;
        }
        best = &f;
    };
    for (const auto& f : found_a) consider(f);
    for (const auto& list : found)
        for (const auto& f : list) consider(f);
    // Type F last, pruned by the best of A to E.
    std::vector<Found> found_f;
    {
        const std::optional<RealRoot> seed = best ? std::optional<RealRoot>(best->area) : std::nullopt;
        for (const auto& m : seed ? f.run(nullptr, &*seed, threads) : f.run())
            found_f.push_back({"F", m.area, [&f, Z = m.Z, th = m.th] {
                                   const auto r = f.rect(Z, th.quadrant());
                                   return corners(th, {value_at(r.L, th.t), value_at(r.B, th.t), value_at(r.R, th.t), value_at(r.T, th.t)},
                                                  false);
                               }});
    }
    for (const auto& x : found_f) consider(x);
    if (stats) {
        stats->f_evaluated = f.stats().evaluated, stats->f_pruned = f.stats().pruned;
        stats->setup_seconds = setup_s, stats->a_to_e_seconds = tasks_s;
        stats->f_generate_seconds = f.stats().generate_seconds, stats->f_evaluate_seconds = f.stats().evaluate_seconds;
    }
    if (!best) return std::nullopt;
    return Rectangle{best->type, best->area, best->corners()};
}

}  // namespace choi
