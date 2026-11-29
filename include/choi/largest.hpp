// The largest rectangle of each type A to F, and the largest rectangle in P (spec/03 3.14,
// 3.21, and spec/06 6.2).
//
//   const prs::SimplePolygon P(ring);        // simple, no three vertices collinear (checked:
//                                            // GeneralPositionError; see general_position.hpp)
//   const auto r = choi::largest_rectangle(P);
//   r->area;                                 // exact (a real algebraic number)
//   r->corners[i].first, r->corners[i].second;  // exact corner coordinates, counterclockwise
//   r->type;                                 // "A", "B1", ..., "F" (the paper's classification)
//   choi::largest_rectangles(P);             // every largest rectangle (exact ties), in canonical order
//   choi::largest(P, nullptr, threads);      // pruned and faster; same answer (largest_all: every one)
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
#include "choi/type_f.hpp"

#include <algorithm>
#include <atomic>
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

// A quick lower bound for the pruning floor (issue #47): the largest of some rectangles that
// stand on one of P's longest edges, each verified exactly. On each of the `edges` longest
// edges, `samples` + 1 evenly spaced points (ends included) each shoot a ray inward along the
// edge's normal; for every pair of points, the rectangle between them, as high as the lowest of
// their rays, is a candidate (halved twice if it fails). A candidate counts only if its four
// sides lie in the closed P (segment_inside: then the rectangle does, P being simple). All
// exact and rational: corners A + s d + h n with n = d rotated a quarter turn, area
// (s_j - s_i) h |d|^2. It is a feasible rectangle's area, so at most the optimum, and pruning
// drops only strictly smaller areas: the answer and its ties are unchanged. A few dozen ray
// shots and segment tests, against the solver's seconds.
inline std::optional<Rational> edge_rectangle_floor(const prs::SimplePolygon& P, const prs::RayShooter& R, int edges = 4,
                                                    int samples = 8) {
    const int n = P.size();
    std::vector<int> order(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) order[static_cast<size_t>(i)] = i;
    auto len2 = [&](int e) {
        const prs::Point &a = P.vertex(e), &b = P.vertex(P.next(e));
        return Rational((b.x - a.x) * (b.x - a.x) + (b.y - a.y) * (b.y - a.y));
    };
    const int m = std::min(edges, n);
    std::partial_sort(order.begin(), order.begin() + m, order.end(), [&](int x, int y) { return len2(x) > len2(y); });
    std::optional<Rational> best;
    for (int k = 0; k < m; ++k) {
        const int e = order[static_cast<size_t>(k)];
        const prs::Point &A = P.vertex(e), &B = P.vertex(P.next(e));
        const Rational dx = B.x - A.x, dy = B.y - A.y, d2 = len2(e);
        const prs::Point normal(-dy, dx);  // inward: P is stored counterclockwise
        auto at = [&](const Rational& s, const Rational& h) { return prs::Point(A.x + s * dx - h * dy, A.y + s * dy + h * dx); };
        std::vector<Rational> sv, hv;
        for (int i = 0; i <= samples; ++i) {
            const Rational s(i, samples);
            sv.push_back(s);
            hv.push_back(R.shoot(at(s, 0), normal).t);
        }
        for (int i = 0; i <= samples; ++i) {
            Rational h = hv[static_cast<size_t>(i)];
            for (int j = i + 1; j <= samples; ++j) {
                if (hv[static_cast<size_t>(j)] < h) h = hv[static_cast<size_t>(j)];
                if (sgn(h) <= 0) break;
                const Rational w = sv[static_cast<size_t>(j)] - sv[static_cast<size_t>(i)];
                Rational hh = h;
                for (int tries = 0; tries < 3; ++tries, hh /= 2) {
                    const Rational area = w * hh * d2;
                    if (best && !(area > *best)) break;
                    const prs::Point c0 = at(sv[static_cast<size_t>(i)], 0), c1 = at(sv[static_cast<size_t>(j)], 0),
                                     c2 = at(sv[static_cast<size_t>(j)], hh), c3 = at(sv[static_cast<size_t>(i)], hh);
                    if (R.segment_inside(c0, c1) && R.segment_inside(c1, c2) && R.segment_inside(c2, c3) && R.segment_inside(c3, c0)) {
                        best = area;
                        break;
                    }
                }
            }
        }
    }
    return best;
}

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
        auto& list = best_[type];
        const int c = list.empty() ? 1 : compare(area, list.front().area);
        if (c < 0) return;
        if (valid && !valid()) {
            ++invalid_candidates();
            return;
        }
        if (c > 0) list.clear();
        list.push_back(Rectangle{type, area, corners()});
    }
    // Per type, its distinct largest rectangles in canonical order.
    std::map<std::string, std::vector<Rectangle>> all() const {
        std::map<std::string, std::vector<Rectangle>> out;
        for (const auto& [type, list] : best_) out.emplace(type, canonical_optima(list));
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

}  // namespace largest_detail

// Every largest rectangle of each type in {"A", "B1", "B2", "B3", "C", "D", "E", "F"}: the
// distinct rectangles of the type's largest area, in canonical order (absent: no rectangle of
// that type). With `seconds`, the time spent per type is added to it, and the shared
// preprocessing (ray shooters, event maps, the mirror image) under "setup".
inline std::map<std::string, std::vector<Rectangle>> largest_rectangles_by_type_all(
    const prs::SimplePolygon& P, std::map<std::string, double>* seconds = nullptr) {
    require_general_position(P);  // throws GeneralPositionError (spec/03 3.27)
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
                for (const auto& m : maxima)
                    best.offer(type, m.area, [&] { return corners(m.th, m.box, mirror); },
                               [&] { return largest_detail::box_in_polygon(*Q, m.th, m.box); });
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

// The largest rectangle in P: the first of largest_rectangles(P) in canonical order, or
// nothing if P contains none of these types.
inline std::optional<Rectangle> largest_rectangle(const prs::SimplePolygon& P) {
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
    // Wall time of each stage: ray shooter, mirror image and event maps; types A to E; type F,
    // split into its candidate generation and its evaluation. With several threads F's
    // generation runs during types A to E (and is included in a_to_e_seconds as well).
    double setup_seconds = 0, a_to_e_seconds = 0, f_generate_seconds = 0, f_evaluate_seconds = 0;
    // The pre-pass floor (issue #47): its area (0 if none) and its time, within setup_seconds.
    double seed_area = 0, seed_seconds = 0;
};
// threads: how many threads to use (1, the default: the calling thread only; 0: all hardware
// threads). The result is the same for every value (spec/03 3.22, 3.23): pruning only ever
// removes areas strictly below one already found, and the result is put in canonical order.
// Only LargestStats (how much was pruned) can differ.
inline std::vector<Rectangle> largest_all(const prs::SimplePolygon& P, LargestStats* stats = nullptr, int threads = 1) {
    require_general_position(P);  // throws GeneralPositionError (spec/03 3.27)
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
    // The pre-pass floor (issue #47): a rectangle on one of the longest edges, verified exactly.
    // It only raises the floor; it is never an answer.
    double seed_area = 0, seed_s = 0;
    {
        const auto t_seed = Clock::now();
        if (const auto seed = largest_detail::edge_rectangle_floor(P, R)) {
            incumbent.offer(RealRoot(*seed));
            seed_area = seed->get_d();
        }
        seed_s = since(t_seed);
    }
    // The event maps of P and of its mirror image, each built on all threads.
    const Mirror Mi(P);
    const prs::SimplePolygon* passes[2] = {&P, &Mi.polygon()};
    std::optional<EventMap> maps[2];
    for (int i = 0; i < 2; ++i) maps[i].emplace(*passes[i], threads);
    const double setup_s = since(t_setup);
    const auto t_tasks = Clock::now();
    // Tasks, in the serial order: per pass and top vertex u, B1, B2, C, D and E (B1, D and E on
    // P only) on one rotation of u's double staircase, then B3.
    enum class Kind { Shared, B3 };
    struct Task {
        int pass, u;
        Kind kind;
    };
    std::vector<Task> tasks;
    for (int pass = 0; pass < 2; ++pass) {
        const prs::SimplePolygon& Q = *passes[pass];
        for (int u = 0; u < Q.size(); ++u) {
            if (!Q.is_reflex(u) || !DoubleStaircase::tangent_range(Q, u)) continue;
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
    // rotations start first, then B3, and F's generation first of all; one thread
    // keeps the serial order (and so the serial run's pruning).
    std::vector<size_t> exec;
    const size_t f_item = tasks.size();
    if (threads == 1) {
        for (size_t i = 0; i < tasks.size(); ++i) exec.push_back(i);
    } else {
        exec.push_back(f_item);
        for (Kind k : {Kind::Shared, Kind::B3})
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
                // A candidate that could be an answer (at least this worker's best) is checked
                // exactly first (issue #3); smaller ones cannot be the answer.
                if ((!v.best || !(m.area < *v.best)) && !largest_detail::box_in_polygon(Q, m.th, m.box)) {
                    ++largest_detail::invalid_candidates();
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
                const auto outs = FamilyEngine::run_shared(M, task.u, parts, listeners);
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
                const TypeB3 b3(M, task.u);
                offer_all("B3", b3.maxima());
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
    // Type F last, pruned by the best of A to E.
    std::vector<Found> found_f;
    {
        const std::optional<RealRoot> seed = top;
        // With no rectangle of A to E, the lower bound 0 prunes nothing but still runs F's
        // evaluation on the threads (review 4); the result is put in canonical order below.
        const RealRoot zero(Rational(0));
        for (const auto& m : f.run(nullptr, seed ? &*seed : &zero, threads))
            found_f.push_back({"F", m.area, [&f, Z = m.Z, th = m.th] {
                                   const auto r = f.rect(Z, th.quadrant());
                                   return corners(th, {value_at(r.L, th.t), value_at(r.B, th.t), value_at(r.R, th.t), value_at(r.T, th.t)},
                                                  false);
                               }});
    }
    for (const auto& x : found_f) raise(x);
    if (stats) {
        stats->f_evaluated = f.stats().evaluated, stats->f_pruned = f.stats().pruned;
        stats->setup_seconds = setup_s, stats->a_to_e_seconds = tasks_s;
        stats->seed_area = seed_area, stats->seed_seconds = seed_s;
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
inline std::optional<Rectangle> largest(const prs::SimplePolygon& P, LargestStats* stats = nullptr, int threads = 1) {
    auto all = largest_all(P, stats, threads);
    if (all.empty()) return std::nullopt;
    return std::move(all.front());
}

}  // namespace choi
