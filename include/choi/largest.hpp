// The largest rectangle of each type A to F (spec/03 3.14 and spec/06 6.2).
//
// Types B2, B3 and C are also run on the mirror image of P, for their mirror placements
// (spec/03 3.10). Every reflex vertex u with a nonempty interval I is taken as the top side
// contact; for types A to E that covers every placement up to the quarter turns the reference
// tests use. Exact areas.
#pragma once

#include "choi/mirror.hpp"
#include "choi/type_a.hpp"
#include "choi/type_b.hpp"
#include "choi/type_b3.hpp"
#include "choi/type_cd.hpp"
#include "choi/type_f.hpp"

#include <map>
#include <optional>
#include <string>

namespace choi {

inline void keep_best(std::map<std::string, RealRoot>& best, const std::string& type, const RealRoot& a) {
    auto it = best.find(type);
    if (it == best.end() || a > it->second) best[type] = a;
}

// Largest area per type in {"A", "B1", "B2", "B3", "C", "D", "E", "F"} (absent: no rectangle).
inline std::map<std::string, RealRoot> largest_by_type(const prs::SimplePolygon& P) {
    std::map<std::string, RealRoot> best;
    {
        prs::Options opt;
        opt.check_simple = false;
        const prs::RayShooter R(P.vertices(), opt);
        const auto A = type_a(R);
        if (A.best) keep_best(best, "A", RealRoot(*A.best));
        TypeF f(R);
        for (const auto& candidate : f.run()) keep_best(best, "F", candidate.area);
    }
    const Mirror Mi(P);
    for (const prs::SimplePolygon* Q : {&P, &Mi.polygon()}) {
        const bool mirror = Q != &P;
        const EventMap M(*Q);
        for (int u = 0; u < Q->size(); ++u) {
            if (!Q->is_reflex(u) || !DoubleStaircase::tangent_range(*Q, u)) continue;
            // (Named objects: a range-for over a temporary's maxima() would dangle.)
            if (!mirror) {
                const TypeB1 b1(M, u);
                for (const auto& m : b1.maxima()) keep_best(best, "B1", m.area);
                const TypeD d(M, u);
                for (const auto& m : d.maxima()) keep_best(best, "D", m.area);
                const TypeE e(M, u);
                for (const auto& m : e.maxima()) keep_best(best, "E", m.area);
            }
            const TypeB2 b2(M, u);
            for (const auto& m : b2.maxima()) keep_best(best, "B2", m.area);
            const TypeB3 b3(M, u);
            for (const auto& m : b3.maxima()) keep_best(best, "B3", m.area);
            const TypeC c(M, u);
            for (const auto& m : c.maxima()) keep_best(best, "C", m.area);
        }
    }
    return best;
}

// The largest rectangle's exact area and one type that attains it (spec/08). Types A to E
// run as in largest_by_type; type F then runs pruned by their best (TypeF::run with a lower
// bound), which skips F's determining sets that cannot beat it. Equal to the largest value
// of largest_by_type (experiment_largest checks this with CHOI_LARGEST_MODE=check).
struct LargestResult {
    RealRoot area;
    std::string type;
    long f_evaluated = 0, f_pruned = 0;
};
inline std::optional<LargestResult> largest(const prs::SimplePolygon& P) {
    std::optional<LargestResult> best;
    // The running best is published as the area floor (area_bounds.hpp): the family engine
    // (B2, C, D, E) skips families and maxima that cannot exceed it. Restored on return.
    const AreaFloorScope floor_scope(nullptr);
    auto keep = [&](const std::string& type, const RealRoot& a) {
        if (!best || a > best->area) best = LargestResult{a, type};
        area_floor() = &best->area;
    };
    prs::Options opt;
    opt.check_simple = false;
    const prs::RayShooter R(P.vertices(), opt);
    const auto A = type_a(R);
    if (A.best) keep("A", RealRoot(*A.best));
    const Mirror Mi(P);
    for (const prs::SimplePolygon* Q : {&P, &Mi.polygon()}) {
        const bool mirror = Q != &P;
        const EventMap M(*Q);
        for (int u = 0; u < Q->size(); ++u) {
            if (!Q->is_reflex(u) || !DoubleStaircase::tangent_range(*Q, u)) continue;
            if (!mirror) {
                const TypeB1 b1(M, u);
                for (const auto& m : b1.maxima()) keep("B1", m.area);
                const TypeD d(M, u);
                for (const auto& m : d.maxima()) keep("D", m.area);
                const TypeE e(M, u);
                for (const auto& m : e.maxima()) keep("E", m.area);
            }
            const TypeB2 b2(M, u);
            for (const auto& m : b2.maxima()) keep("B2", m.area);
            const TypeB3 b3(M, u);
            for (const auto& m : b3.maxima()) keep("B3", m.area);
            const TypeC c(M, u);
            for (const auto& m : c.maxima()) keep("C", m.area);
        }
    }
    TypeF f(R);
    const RealRoot seed = best ? best->area : RealRoot(Rational(0));
    const auto fc = best ? f.run(nullptr, &seed) : f.run();
    for (const auto& candidate : fc) keep("F", candidate.area);
    if (best) best->f_evaluated = f.stats().evaluated, best->f_pruned = f.stats().pruned;
    return best;
}

}  // namespace choi
