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
};
inline std::optional<Rectangle> largest(const prs::SimplePolygon& P, LargestStats* stats = nullptr) {
    using largest_detail::corners;
    std::optional<Rectangle> best;
    const AreaFloorScope floor_scope(nullptr);
    // A larger area, or an equal area of an earlier type, replaces the best. Corners are
    // computed only then.
    auto offer = [&](const std::string& type, const RealRoot& area,
                     const std::function<std::array<std::pair<RealRoot, RealRoot>, 4>()>& rect_corners) {
        if (best) {
            const int c = compare(area, best->area);
            if (c < 0 || (c == 0 && !(type < best->type))) return;
        }
        best = Rectangle{type, area, rect_corners()};
        area_floor() = &best->area;
    };
    prs::Options opt;
    opt.check_simple = false;
    const prs::RayShooter R(P.vertices(), opt);
    {
        const auto A = type_a(R);
        for (const auto& sq : A.squares)
            offer("A", RealRoot(sq.area), [&] {
                std::array<std::pair<RealRoot, RealRoot>, 4> c;
                for (int i = 0; i < 4; ++i) c[i] = {RealRoot(sq.corner[i].x), RealRoot(sq.corner[i].y)};
                return c;
            });
    }
    const Mirror Mi(P);
    for (const prs::SimplePolygon* Q : {&P, &Mi.polygon()}) {
        const bool mirror = Q != &P;
        const EventMap M(*Q);
        for (int u = 0; u < Q->size(); ++u) {
            if (!Q->is_reflex(u) || !DoubleStaircase::tangent_range(*Q, u)) continue;
            auto offer_all = [&](const std::string& type, const auto& maxima) {
                for (const auto& m : maxima) offer(type, m.area, [&] { return corners(m.th, m.box, mirror); });
            };
            if (!mirror) {
                const TypeB1 b1(M, u);
                offer_all("B1", b1.maxima());
            }
            // B2, C, D and E (D and E on P only) on one rotation of u's double staircase.
            TypeB2 b2(*Q, u, DeferredFamilies{});
            TypeC c(*Q, u, DeferredFamilies{});
            TypeD d(*Q, u, DeferredFamilies{});
            TypeE e(*Q, u, DeferredFamilies{});
            std::vector<std::pair<FamilyEngine::Generator, FamilyEngine::Updater>> parts{{b2.generator(), b2.updater()},
                                                                                         {c.generator(), c.updater()}};
            if (!mirror) {
                parts.emplace_back(d.generator(), d.updater());
                parts.emplace_back(e.generator(), e.updater());
            }
            const auto outs = FamilyEngine::run_shared(M, u, parts);
            offer_all("B2", outs[0]);
            offer_all("C", c.accept(M, outs[1]));
            if (!mirror) {
                offer_all("D", outs[2]);
                offer_all("E", outs[3]);
            }
            const TypeB3 b3(M, u);
            offer_all("B3", b3.maxima());
        }
    }
    TypeF f(R);
    const RealRoot seed = best ? best->area : RealRoot(Rational(0));
    for (const auto& m : best ? f.run(nullptr, &seed) : f.run())
        offer("F", m.area, [&] {
            const auto r = f.rect(m.Z, m.th.quadrant());
            return corners(m.th, {value_at(r.L, m.th.t), value_at(r.B, m.th.t), value_at(r.R, m.th.t), value_at(r.T, m.th.t)}, false);
        });
    if (stats) stats->f_evaluated = f.stats().evaluated, stats->f_pruned = f.stats().pruned;
    return best;
}

}  // namespace choi
