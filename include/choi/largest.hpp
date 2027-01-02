// The largest rectangle of each type A to F, and the largest rectangle in P (spec/03 3.14,
// 3.21, 3.39, and spec/06 6.2).
//
//   const prs::SimplePolygon P(ring);        // simple polygon accepted by prs::SimplePolygon
//                                            // (collinear non-consecutive vertices supported;
//                                            // strip 180-degree vertices with without_straight_angles)
//   const auto r = choi::largest_rectangle(P);
//   r->area;                                 // exact (a real algebraic number)
//   r->corners[i].first, r->corners[i].second;  // exact corner coordinates, counterclockwise
//   r->type;                                 // "A", "B1", ..., "F" (the paper's classification)
//   choi::largest_rectangles(P);             // every largest rectangle (exact ties), in canonical order
//   choi::largest(P, nullptr, threads);      // the same, on several threads (largest_all: every one)
//   choi::largest_rectangle_full(P);         // the same rectangle, by the full per-type solver (reference)
//
// Types B2, B3 and C are also run on the mirror image of P, for their mirror placements
// (spec/03 3.10); their rectangles are mapped back to P. Every reflex vertex u with a nonempty
// interval I is taken as the top side contact; for types A to E that covers every placement
// up to the quarter turns the reference tests use.
#pragma once

#include "choi/general_position.hpp"
#include "choi/mirror.hpp"
#include "choi/parallel.hpp"
#include "choi/type_a.hpp"
#include "choi/type_b.hpp"
#include "choi/type_b3.hpp"
#include "choi/type_cd.hpp"
#include "choi/raster_bound.hpp"
#include "choi/type_f.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <string>

namespace choi {

struct Rectangle {
    std::string type;
    RealRoot area;
    // In P's coordinates, counterclockwise, exact.
    std::array<std::pair<RealRoot, RealRoot>, 4> corners;
    // The direction of the side from corner 0 to corner 1, in radians in [0, pi/2) (approximate).
    // Computed from the exact ratio of the side's components, folded to magnitude at most 1,
    // so neither translation nor scale loses it (reviews 4 and its follow-up: rounding the
    // components overflowed to infinity or underflowed to zero at extreme scales).
    double angle() const {
        RealRoot dx, dy;
        qqbar_sub(dx.raw(), corners[1].first.raw(), corners[0].first.raw());
        qqbar_sub(dy.raw(), corners[1].second.raw(), corners[0].second.raw());
        const RealRoot zero(Rational(0));
        if (dx == zero || dy == zero) return 0.0;  // an axis-parallel side
        RealRoot adx, ady, r;
        qqbar_abs(adx.raw(), dx.raw());
        qqbar_abs(ady.raw(), dy.raw());
        const double half_pi = 1.5707963267948966;
        double a;  // the direction modulo pi, in (-pi/2, pi/2)
        if (!(ady > adx)) {
            qqbar_div(r.raw(), dy.raw(), dx.raw());  // |r| <= 1
            a = std::atan(r.approx());
        } else {
            qqbar_div(r.raw(), dx.raw(), dy.raw());  // |r| < 1
            const double s = r > zero ? 1.0 : -1.0;
            a = s * half_pi - std::atan(r.approx());
        }
        while (a < 0) a += half_pi;
        while (a >= half_pi) a -= half_pi;
        return a;
    }
};

namespace largest_detail {

// Candidates rejected by the exact containment check below, over the process (tests: 0 on
// input in general position, where every type's conditions are complete).
inline std::atomic<long>& invalid_candidates() {
    static std::atomic<long> n{0};
    return n;
}

// Whether a Type A square (corners c0, c1, c2, c3 counterclockwise, exact points) lies in Q,
// by the final gate's own test (issue #155): in the axes whose x axis runs along c0 -> c1, the
// square is the box [x(c0), x(c2)] x [y(c0), y(c2)]. The direction (dx, dy) is the x axis of
// Angle(q, t) for q = 0: (1, t); 1: (-t, 1); 2: (-1, -t); 3: (t, -1), with t >= 0.
inline bool square_in_polygon(const prs::SimplePolygon& Q, const std::array<prs::Point, 4>& c) {
    const Rational dx = c[1].x - c[0].x, dy = c[1].y - c[0].y;
    int q;
    Rational t;
    if (dx > 0 && dy >= 0) q = 0, t = dy / dx;
    else if (dy > 0 && dx <= 0) q = 1, t = -dx / dy;
    else if (dx < 0 && dy <= 0) q = 2, t = dy / dx;
    else if (dy < 0 && dx >= 0) q = 3, t = -dx / dy;
    else return false;  // a degenerate square
    const Angle th(q, t);
    const LocalValue a = local_at(c[0], th), b = local_at(c[2], th);
    return containment_detail::box_in_polygon(Q, th, {a.x, a.y, b.x, b.y});
}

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

// Exact ties (issue #6, spec/03 3.23). A rectangle's canonical form lists its corners
// counterclockwise from the lowest one (of two lowest, the left one: sides parallel to the
// axes). The same rectangle reported several times (by several types at a breaking
// configuration, by the labellings of an F2 rectangle, or by the mirror pass) has the same
// canonical corners. Only exact comparisons are used.
inline Rectangle canonical(Rectangle r) {
    int k = 0;
    for (int i = 1; i < 4; ++i) {
        const auto& a = r.corners[i];
        const auto& b = r.corners[k];
        const int cy = compare(a.second, b.second);
        if (cy < 0 || (cy == 0 && a.first < b.first)) k = i;
    }
    std::rotate(r.corners.begin(), r.corners.begin() + k, r.corners.end());
    return r;
}
// The canonical order of rectangles in canonical form: lexicographic in (x0, y0, ..., x3, y3).
inline int compare_corners(const Rectangle& a, const Rectangle& b) {
    for (int i = 0; i < 4; ++i) {
        if (const int c = compare(a.corners[i].first, b.corners[i].first)) return c;
        if (const int c = compare(a.corners[i].second, b.corners[i].second)) return c;
    }
    return 0;
}
// The distinct rectangles of v in canonical order, in canonical form. A rectangle reported
// more than once keeps the earliest of its types in the order A, B1, ..., F.
inline std::vector<Rectangle> canonical_optima(std::vector<Rectangle> v) {
    for (auto& r : v) r = canonical(std::move(r));
    std::sort(v.begin(), v.end(), [](const Rectangle& a, const Rectangle& b) {
        const int c = compare_corners(a, b);
        return c != 0 ? c < 0 : a.type < b.type;
    });
    std::vector<Rectangle> out;
    for (auto& r : v)
        if (out.empty() || compare_corners(out.back(), r) != 0) out.push_back(std::move(r));
    return out;
}

class Best {
   public:
    // Keeps every rectangle of the largest area per type (exact ties are all kept); corners
    // are computed only for those.
    // valid: an exact containment check, run only for a rectangle that would be kept.
    void offer(const std::string& type, const RealRoot& area,
               const std::function<std::array<std::pair<RealRoot, RealRoot>, 4>()>& corners,
               const std::function<bool()>& valid = {}) {
        // The type's list is created only for a candidate that passes the check, so a type
        // whose candidates are all rejected has no entry (issue #59: an empty list reached
        // largest_rectangles_by_type's front()).
        const auto it = best_.find(type);
        const int c = it == best_.end() || it->second.empty() ? 1 : compare(area, it->second.front().area);
        if (c < 0) return;
        if (valid && !valid()) {
            ++invalid_candidates();
            return;
        }
        auto& list = it == best_.end() ? best_[type] : it->second;
        if (c > 0) list.clear();
        list.push_back(Rectangle{type, area, corners()});
    }
    // Per type, its distinct largest rectangles in canonical order; every list is nonempty.
    std::map<std::string, std::vector<Rectangle>> all() const {
        std::map<std::string, std::vector<Rectangle>> out;
        for (const auto& [type, list] : best_)
            if (!list.empty()) out.emplace(type, canonical_optima(list));
        return out;
    }

   private:
    std::map<std::string, std::vector<Rectangle>> best_;
};

// Of the per-type lists, the distinct rectangles of the largest area, in canonical order.
inline std::vector<Rectangle> overall_optima(const std::map<std::string, std::vector<Rectangle>>& by_type) {
    std::vector<Rectangle> top;
    for (const auto& [type, list] : by_type) {
        if (list.empty()) continue;
        if (!top.empty()) {
            const int c = compare(list.front().area, top.front().area);
            if (c < 0) continue;
            if (c > 0) top.clear();
        }
        top.insert(top.end(), list.begin(), list.end());
    }
    return canonical_optima(std::move(top));
}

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

// Fast exact rational lower bound on the largest rectangle in a strictly convex polygon:
// samples several rational orientations and chord pairs; by convexity, any closed axis-aligned
// rectangle whose four corners lie on two chords of P lies in P, so its exact rational area is
// a certified lower bound for Type F pruning without affecting the returned optimum set.
inline std::optional<RealRoot> convex_seed_area(const prs::SimplePolygon& P) {
    if (!P.strictly_convex()) return std::nullopt;
    const int n = P.size();
    const std::array<Rational, 6> slopes{Rational(0), Rational(1, 4), Rational(1, 2),
                                         Rational(1), Rational(2), Rational(4)};
    const std::array<Rational, 4> fracs{Rational(1, 8), Rational(1, 5), Rational(1, 4), Rational(3, 10)};
    Rational best(0);
    std::vector<Rational> X(static_cast<size_t>(n)), Y(static_cast<size_t>(n));
    for (const Rational& t : slopes) {
        const Rational scale = Rational(1) + t * t;
        Rational y_min, y_max;
        for (int i = 0; i < n; ++i) {
            const prs::Point& p = P.vertex(i);
            X[static_cast<size_t>(i)] = p.x + p.y * t;
            Y[static_cast<size_t>(i)] = p.y - p.x * t;
            if (i == 0 || Y[static_cast<size_t>(i)] < y_min) y_min = Y[static_cast<size_t>(i)];
            if (i == 0 || Y[static_cast<size_t>(i)] > y_max) y_max = Y[static_cast<size_t>(i)];
        }
        const Rational span = y_max - y_min;
        if (span <= 0) continue;
        auto chord_x = [&](const Rational& y, Rational& xl, Rational& xr) {
            bool any = false;
            for (int i = 0; i < n; ++i) {
                const int j = P.next(i);
                const Rational &ya = Y[static_cast<size_t>(i)], &yb = Y[static_cast<size_t>(j)];
                if ((ya < y && yb < y) || (ya > y && yb > y)) continue;
                const Rational &xa = X[static_cast<size_t>(i)], &xb = X[static_cast<size_t>(j)];
                auto add = [&](const Rational& x) {
                    if (!any) {
                        xl = xr = x;
                        any = true;
                    } else {
                        if (x < xl) xl = x;
                        if (x > xr) xr = x;
                    }
                };
                if (ya == yb) {
                    add(xa);
                    add(xb);
                } else {
                    add(xa + (y - ya) * (xb - xa) / (yb - ya));
                }
            }
            return any;
        };
        for (const Rational& f : fracs) {
            const Rational y_lo = y_min + f * span, y_hi = y_max - f * span;
            if (!(y_hi > y_lo)) continue;
            Rational l1, r1, l2, r2;
            if (!chord_x(y_lo, l1, r1) || !chord_x(y_hi, l2, r2)) continue;
            const Rational L = l1 > l2 ? l1 : l2;
            const Rational R = r1 < r2 ? r1 : r2;
            if (R > L) {
                const Rational area = (R - L) * (y_hi - y_lo) / scale;
                if (area > best) best = area;
            }
        }
    }
    if (best > 0) return RealRoot(best);
    return std::nullopt;
}

}  // namespace largest_detail

// Every largest rectangle of each type in {"A", "B1", "B2", "B3", "C", "D", "E", "F"}: the
// distinct rectangles of the type's largest area, in canonical order (absent: no rectangle of
// that type). With `seconds`, the time spent per type is added to it, and the shared
// preprocessing (ray shooters, event maps, the mirror image) under "setup".
inline std::map<std::string, std::vector<Rectangle>> largest_rectangles_by_type_all(
    const prs::SimplePolygon& P, std::map<std::string, double>* seconds = nullptr) {
    const bool has_collinear = collinear_triple(P).has_value();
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
            // Every type passes the final gate (issue #155), A and F included.
            for (const auto& sq : A.squares)
                best.offer(
                    "A", RealRoot(sq.area),
                    [&] {
                        std::array<std::pair<RealRoot, RealRoot>, 4> c;
                        for (int i = 0; i < 4; ++i) c[i] = {RealRoot(sq.corner[i].x), RealRoot(sq.corner[i].y)};
                        return c;
                    },
                    [&] { return largest_detail::square_in_polygon(P, sq.corner); });
        }
        {
            const Timer tf(seconds, "F");
            TypeF f(R, has_collinear);
            for (const auto& m : f.run()) {
                auto box = [&] {
                    const auto r = f.rect(m.Z, m.th.quadrant());
                    return std::array<FieldValue, 4>{value_at(r.L, m.th.t), value_at(r.B, m.th.t), value_at(r.R, m.th.t),
                                                     value_at(r.T, m.th.t)};
                };
                best.offer("F", m.area, [&] { return corners(m.th, box(), false); },
                           [&] { return containment_detail::box_in_polygon(P, m.th, box()); });
            }
        }
        // Convex polygons have zero reflex vertices, so Types B1-E have no top-vertex tasks;
        // skip Mirror and both EventMap constructions entirely.
        if (!P.strictly_convex()) {
            setup.emplace(seconds, "setup");
            const Mirror Mi(P);
            setup.reset();
            for (const prs::SimplePolygon* Q : {&P, &Mi.polygon()}) {
                const bool mirror = Q != &P;
                setup.emplace(seconds, "setup");
                const EventMap M(*Q, 1, has_collinear, mirror ? nullptr : &R);
                setup.reset();
                for (int u = 0; u < Q->size(); ++u) {
                    if (!Q->is_reflex(u) || !DoubleStaircase::tangent_range(*Q, u)) continue;
                    auto offer_all = [&](const std::string& type, const auto& maxima) {
                        for (const auto& m : maxima)
                            best.offer(type, m.area, [&] { return corners(m.th, m.box, mirror); },
                                       [&] { return containment_detail::box_in_polygon(*Q, m.th, m.box); });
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
        }
    }
    return best.all();
}

// The largest rectangle of each type: the first, in canonical order, of
// largest_rectangles_by_type_all.
inline std::map<std::string, Rectangle> largest_rectangles_by_type(const prs::SimplePolygon& P,
                                                                   std::map<std::string, double>* seconds = nullptr) {
    std::map<std::string, Rectangle> out;
    for (auto& [type, list] : largest_rectangles_by_type_all(P, seconds)) out.emplace(type, std::move(list.front()));
    return out;
}

// Every largest rectangle in P (exact ties): the distinct rectangles of the largest area, in
// canonical order, each with the earliest type (A, B1, ..., F) that reports it.
inline std::vector<Rectangle> largest_rectangles(const prs::SimplePolygon& P) {
    return largest_detail::overall_optima(largest_rectangles_by_type_all(P));
}

// The largest rectangle in P by the full per-type solver: the first of largest_rectangles(P)
// in canonical order, or nothing if P contains none of these types. The reference for
// largest_rectangle(P) and largest(P), which give the same rectangle faster (issue #53).
inline std::optional<Rectangle> largest_rectangle_full(const prs::SimplePolygon& P) {
    auto all = largest_rectangles(P);
    if (all.empty()) return std::nullopt;
    return std::move(all.front());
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

// Every largest rectangle in P, by the pruned solver (spec/08): the same list as
// largest_rectangles(P), the distinct rectangles of the largest area in canonical order, each
// with the earliest type that reports it (spec/03 3.23).
// - Types A to E run first, B1, B2, C, D and E on one shared rotation per top vertex.
// - Their running best is published as the area floor (area_bounds.hpp). The solvers skip
//   work whose area is provably below it; equal areas are kept, so every tied rectangle
//   survives.
// - Type F runs last, pruned by that floor (TypeF::run with a lower bound).
// experiment_largest compares it with the full solver with CHOI_LARGEST_MODE=check.
struct LargestStats {
    long f_evaluated = 0, f_pruned = 0;
    // Candidates the final exact containment gate rejected (issue #155). Each one is a
    // generator bug: it is discarded, and the answer stays correct, but it should be seen.
    long invalid_candidates = 0;
    // Wall time of each stage: ray shooter, mirror image and event maps; types A to E; type F,
    // split into its candidate generation and its evaluation. With several threads F's
    // generation runs during types A to E (and is included in a_to_e_seconds as well).
    double setup_seconds = 0, a_to_e_seconds = 0, f_generate_seconds = 0, f_evaluate_seconds = 0;
};
// threads: how many threads to use (1, the default: the calling thread only; 0: all hardware
// threads). The result is the same for every value (spec/03 3.22, 3.23): pruning only ever
// removes areas strictly below one already found, and the result is put in canonical order.
// Only LargestStats (how much was pruned) can differ.
// lower_bound (optional): an area known to be at most the largest area in P, such as that of
// a rectangle verified to lie in P. It is the area floor from the start, so every solver
// prunes against it at once; the result is unchanged, since only areas strictly below it are
// dropped (issue #152). A bound above the largest area loses the answer: callers must
// guarantee it.
inline std::vector<Rectangle> largest_all(const prs::SimplePolygon& P, LargestStats* stats = nullptr, int threads = 1,
                                          const RealRoot* lower_bound = nullptr) {
    const bool has_collinear = collinear_triple(P).has_value();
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
    const AreaFloorScope floor_scope(lower_bound);
    Incumbent incumbent;
    if (lower_bound) incumbent.offer(*lower_bound);
    prs::Options opt;
    opt.check_simple = false;
    const bool convex = P.strictly_convex();
    // Skip Mirror and EventMap construction on strictly convex polygons (zero reflex vertices).
    // On non-convex polygons with threads > 1, build the RayShooters for P and Mirror(P) in
    // parallel, and reuse both inside EventMap so P's RayShooter is never built twice.
    std::optional<Mirror> Mi;
    std::optional<prs::RayShooter> R_opt, R_mirror_opt;
    if (convex) {
        R_opt.emplace(P.vertices(), opt);
    } else {
        Mi.emplace(P);
        parallel_for(2, threads, [&](size_t idx, int) {
            if (idx == 0) R_opt.emplace(P.vertices(), opt);
            else R_mirror_opt.emplace(Mi->polygon().vertices(), opt);
        });
    }
    const prs::RayShooter& R = *R_opt;
    std::atomic<long> rejected{0};  // by the final containment gate, in this call (issue #155)
    std::vector<Found> found_a;
    {
        // A square that could be the answer (at least the best so far) passes the final gate
        // before it raises the shared floor (issue #155).
        const auto A = type_a(R);
        std::optional<RealRoot> a_best;
        for (const auto& sq : A.squares) {
            const RealRoot area(sq.area);
            if (!a_best || !(area < *a_best)) {
                if (!largest_detail::square_in_polygon(P, sq.corner)) {
                    ++largest_detail::invalid_candidates();
                    ++rejected;
                    continue;
                }
                if (!a_best || area > *a_best) a_best = area;
            }
            Corners c;
            for (int i = 0; i < 4; ++i) c[i] = {RealRoot(sq.corner[i].x), RealRoot(sq.corner[i].y)};
            found_a.push_back({"A", area, [c] { return c; }});
            incumbent.offer(found_a.back().area);
        }
    }
    // Issue #186: skip the tasks of reflex vertices, and the F sets with an edge, that no rectangle
    // with area >= the raster lower bound can touch. A task's rectangles all touch its top vertex
    // (the staircase's rectangles have a corner at u; B3's top side holds u), and an F set's
    // rectangle touches its edges. CHOI_RASTER_SKIP_OFF turns it off (timing, debugging).
    static const bool raster_skip = std::getenv("CHOI_RASTER_SKIP_OFF") == nullptr;
    std::optional<RasterReach> reach;
    int reflex_count = 0;
    for (int i = 0; i < P.size(); ++i) reflex_count += P.is_reflex(i) ? 1 : 0;
    // Few reflex vertices: the solver is fast and the bound keeps most intervals (convex: no A-E
    // tasks at all). shortcut: the cut-off 4 is a guess; raster_reach also stops early when its
    // coarse pass rules out nothing, so it matters little. Tune it if small polygons regress.
    if (raster_skip && reflex_count >= 4) {
        // Centred exactly before rounding, so each double is within u * Rmax of its value (a
        // polygon far from the origin would otherwise round to u * |x|; raster_bound.hpp).
        Rational x0 = P.vertex(0).x, x1 = x0, y0 = P.vertex(0).y, y1 = y0;
        for (int i = 1; i < P.size(); ++i) {
            x0 = std::min(x0, P.vertex(i).x), x1 = std::max(x1, P.vertex(i).x);
            y0 = std::min(y0, P.vertex(i).y), y1 = std::max(y1, P.vertex(i).y);
        }
        const Rational cx = (x0 + x1) / 2, cy = (y0 + y1) / 2;
        std::vector<std::pair<double, double>> pts;
        for (int i = 0; i < P.size(); ++i) pts.emplace_back(Rational(P.vertex(i).x - cx).get_d(), Rational(P.vertex(i).y - cy).get_d());
        reach = raster_reach(pts);
    }
    // The reach masks in each pass's own numbering (pass 1 is the mirror).
    std::vector<char> tops[2], edges[2];
    const prs::SimplePolygon* passes[2] = {&P, convex ? nullptr : &Mi->polygon()};
    std::optional<EventMap> maps[2];
    if (!convex) {
        // With the raster skip, L(p, .) only for the reflex vertices whose tasks will run.
        if (reach) {
            tops[0] = reach->vertex;
            edges[0] = reach->edge;
            tops[1].resize(reach->vertex.size());
            edges[1].resize(reach->edge.size());
            for (int i = 0; i < P.size(); ++i) {
                tops[1][static_cast<size_t>(i)] = reach->vertex[static_cast<size_t>(Mi->vertex_to_original(i))];
                edges[1][static_cast<size_t>(i)] = reach->edge[static_cast<size_t>(Mi->edge_to_original(i))];
            }
        }
        maps[0].emplace(*passes[0], threads, has_collinear, &R, reach ? &tops[0] : nullptr);
        maps[1].emplace(*passes[1], threads, has_collinear, &*R_mirror_opt, reach ? &tops[1] : nullptr);
    }
    const double setup_s = since(t_setup);
    const auto t_tasks = Clock::now();
    // Tasks: per pass and top vertex u, B1/B2/C/D/E on one shared rotation, plus B3 split
    // per visible reflex right-contact v when threads > 1 (finer granularity reduces
    // multi-thread tail latency and refreshes incumbent between right contacts, issue #105).
    enum class Kind { Shared, B3 };
    struct B3Top {  // u's setup, built once and shared by its per-(u, v) B3 tasks
        int pass, u;
        std::unique_ptr<TypeB3::Top> top;
    };
    struct Task {
        int pass, u;
        Kind kind;
        int v = -1;          // B3 right-contact vertex
        size_t b3_top = 0;   // index into b3_tops
        size_t est_cost = 0; // work estimate for heaviest-first scheduling (threads > 1)
    };
    std::vector<B3Top> b3_tops;
    std::vector<Task> tasks;
    if (!convex) {
        for (int pass = 0; pass < 2; ++pass) {
            const prs::SimplePolygon& Q = *passes[pass];
            const EventMap& M = *maps[pass];
            for (int u = 0; u < Q.size(); ++u) {
                if (!Q.is_reflex(u) || !DoubleStaircase::tangent_range(Q, u)) continue;
                if (reach && !reach->vertex[static_cast<size_t>(pass == 1 ? Mi->vertex_to_original(u) : u)]) continue;
                // Shared rotation cost scales with visible vertices and event count around u;
                // pass 0 also runs B1, D, and E so weight it higher than mirror pass 1.
                const size_t vis_cnt = M.met_leftward(u).size() + M.met_downward(u).size();
                const size_t shared_cost = (pass == 0 ? 3u : 1u) * (vis_cnt + 1u);
                tasks.push_back({pass, u, Kind::Shared, -1, 0, shared_cost});
                if (threads == 1) {
                    tasks.push_back({pass, u, Kind::B3, -1, 0, vis_cnt});
                } else {
                    const size_t top_idx = b3_tops.size();
                    b3_tops.push_back({pass, u, nullptr});
                    for (int v = 0; v < Q.size(); ++v) {
                        if (v == u || !Q.is_reflex(v) || !M.sees_vertex(u, v)) continue;
                        if (reach && !tops[pass][static_cast<size_t>(v)]) continue;  // v on the right side
                        const size_t b3_cost = M.met_downward(v).size() + M.C(v, u).size() + 1u;
                        tasks.push_back({pass, u, Kind::B3, v, top_idx, b3_cost});
                    }
                }
            }
        }
    }
    if (threads > 1 && !b3_tops.empty()) {
        parallel_for(b3_tops.size(), threads, [&](size_t bi, int) {
            B3Top& bt = b3_tops[bi];
            bt.top = std::make_unique<TypeB3::Top>(*maps[bt.pass], bt.u);
        });
    }
    struct View {  // a worker's copy of the running best, published as its area floor
        std::optional<RealRoot> best;
        unsigned seen = 0;
    };
    std::vector<View> views(static_cast<size_t>(threads));
    std::vector<std::vector<Found>> found(tasks.size());
    // Type F's DSs are generated meanwhile, as one more item; they need no running best.
    TypeF f(R, has_collinear);
    if (reach) f.skip_edges(reach->edge);
    // Order of execution (not of combination): with several threads, start F's generation
    // first, then Shared rotations sorted heaviest-first (raising the incumbent floor early
    // and avoiding tail stragglers), then fine-grained per-(pass, u, v) B3 tasks sorted
    // heaviest-first. One thread keeps the exact serial order.
    std::vector<size_t> exec;
    const size_t f_item = tasks.size();
    if (threads == 1) {
        for (size_t i = 0; i < tasks.size(); ++i) exec.push_back(i);
    } else if (!tasks.empty()) {
        // Overlap F's DS generation with A-E tasks; when there are no A-E tasks (convex
        // polygons), let f.run(..., threads) parallelize generate() across all threads.
        exec.push_back(f_item);
        for (Kind k : {Kind::Shared, Kind::B3}) {
            std::vector<size_t> group;
            for (size_t i = 0; i < tasks.size(); ++i)
                if (tasks[i].kind == k) group.push_back(i);
            std::stable_sort(group.begin(), group.end(),
                             [&](size_t a, size_t b) { return tasks[a].est_cost > tasks[b].est_cost; });
            exec.insert(exec.end(), group.begin(), group.end());
        }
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
                // A candidate that could be an answer (at least this worker's best) is checked
                // exactly first (issue #3); smaller ones cannot be the answer.
                if ((!v.best || !(m.area < *v.best)) && !containment_detail::box_in_polygon(Q, m.th, m.box)) {
                    ++largest_detail::invalid_candidates();
                    rejected.fetch_add(1, std::memory_order_relaxed);
                    continue;
                }
                found[i].push_back({type, m.area, [th = m.th, box = m.box, mirror] { return corners(th, box, mirror); }});
                if (!v.best || m.area > *v.best) {  // raise this worker's floor, and the shared best
                    incumbent.offer(m.area);
                    v.best = m.area;
                    area_floor() = &*v.best;
                }
            }
        };
        switch (task.kind) {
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
                // B1 listens to the same rotation with its own procedure (spec/03 3.24).
                TypeB1 b1(M, task.u, DeferredFamilies{});
                std::vector<RotationListener> listeners;
                if (!mirror) listeners.push_back(b1.listener());
                const auto outs = FamilyEngine::run_shared(M, task.u, parts, listeners, reach ? &tops[task.pass] : nullptr,
                                                           reach ? &edges[task.pass] : nullptr);
                if (!mirror) offer_all("B1", b1.maxima());
                offer_all("B2", outs[0]);
                offer_all("C", c.accept(M, outs[1]));
                if (!mirror) {
                    offer_all("D", outs[2]);
                    offer_all("E", outs[3]);
                }
                break;
            }
            case Kind::B3: {
                if (task.v >= 0) {
                    const B3Top& bt = b3_tops[task.b3_top];
                    const TypeB3 b3(M, task.u, task.v, *bt.top, reach ? &edges[task.pass] : nullptr);
                    offer_all("B3", b3.maxima());
                } else {
                    const TypeB3 b3(M, task.u, false, nullptr, nullptr, reach ? &tops[task.pass] : nullptr,
                                    reach ? &edges[task.pass] : nullptr);
                    offer_all("B3", b3.maxima());
                }
                break;
            }
        }
    });
    const double tasks_s = since(t_tasks);
    // The largest area of A to E (exact; the order of the tasks does not matter).
    std::optional<RealRoot> top;
    auto raise = [&](const Found& x) {
        if (!top || x.area > *top) top = x.area;
    };
    for (const auto& x : found_a) raise(x);
    for (const auto& list : found)
        for (const auto& x : list) raise(x);
    // Type F last, pruned by the best of A to E (plus a cheap certified convex seed when P is
    // strictly convex).
    std::vector<Found> found_f;
    {
        std::optional<RealRoot> seed = top;
        if (lower_bound && (!seed || *lower_bound > *seed)) seed = *lower_bound;
        if (const auto cs = largest_detail::convex_seed_area(P); cs && (!seed || *cs > *seed)) seed = cs;
        // With no rectangle of A to E, the lower bound 0 prunes nothing but still runs F's
        // evaluation on the threads (review 4); the result is put in canonical order below.
        const RealRoot zero(Rational(0));
        // Largest first, so that only the candidates that could be the answer (at least the
        // best so far, ties included) pass the final gate (issue #155).
        const auto fr = f.run(nullptr, seed ? &*seed : &zero, threads);
        std::vector<size_t> order(fr.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::stable_sort(order.begin(), order.end(), [&](size_t i, size_t j) { return fr[j].area < fr[i].area; });
        for (const size_t i : order) {
            const auto& m = fr[i];
            auto box = [&f, Z = m.Z, th = m.th] {
                const auto r = f.rect(Z, th.quadrant());
                return std::array<FieldValue, 4>{value_at(r.L, th.t), value_at(r.B, th.t), value_at(r.R, th.t), value_at(r.T, th.t)};
            };
            if (!top || !(m.area < *top)) {
                if (!containment_detail::box_in_polygon(P, m.th, box())) {
                    ++largest_detail::invalid_candidates();
                    ++rejected;
                    continue;
                }
                if (!top || m.area > *top) top = m.area;
            }
            found_f.push_back({"F", m.area, [box, th = m.th] { return corners(th, box(), false); }});
        }
    }
    for (const auto& x : found_f) raise(x);
    if (stats) {
        stats->f_evaluated = f.stats().evaluated, stats->f_pruned = f.stats().pruned;
        stats->invalid_candidates = rejected.load();
        stats->setup_seconds = setup_s, stats->a_to_e_seconds = tasks_s;
        stats->f_generate_seconds = f.stats().generate_seconds, stats->f_evaluate_seconds = f.stats().evaluate_seconds;
    }
    // Every rectangle of the largest area (pruning keeps equal areas), deduplicated and in
    // canonical order.
    std::vector<Rectangle> out;
    if (!top) return out;
    auto take = [&](const Found& x) {
        if (x.area == *top) out.push_back(Rectangle{x.type, x.area, x.corners()});
    };
    for (const auto& x : found_a) take(x);
    for (const auto& list : found)
        for (const auto& x : list) take(x);
    for (const auto& x : found_f) take(x);
    return largest_detail::canonical_optima(std::move(out));
}

// The largest rectangle in P by the pruned solver: the first of largest_all(P) in canonical
// order, the same as largest_rectangle(P), for any number of threads.
inline std::optional<Rectangle> largest(const prs::SimplePolygon& P, LargestStats* stats = nullptr, int threads = 1,
                                        const RealRoot* lower_bound = nullptr) {
    auto all = largest_all(P, stats, threads, lower_bound);
    if (all.empty()) return std::nullopt;
    return std::move(all.front());
}

// The largest rectangle in P: the first in canonical order of every largest rectangle, or
// nothing if P contains none of these types. Computed by the pruned solver on one thread
// (issue #53): the same rectangle (area, type and corners) as largest_rectangle_full(P),
// the full per-type solver, which stays available as the reference.
inline std::optional<Rectangle> largest_rectangle(const prs::SimplePolygon& P) { return largest(P); }

}  // namespace choi
