#pragma once

#include "choi/families.hpp"

#include <ostream>

namespace choi_test {

using choi::Rational;
using choi::RealRoot;
using prs::Point;

// Issue #85: keep a structural-cut probe distinct from the general singleton corpus.
enum class SupportAtCut { Retained, Inserted, Invalidated };
enum class BoxAtCut { Isolated, FeasibleNearby, Outside };

inline bool structural_singletons(std::ostream& log) {
    const prs::SimplePolygon P(std::vector<Point>{{0, 0}, {4, 0}, {4, 4}, {2, 1}, {0, 4}});
    const choi::EventMap M(P);
    const auto anchor = choi::vertex_anchor(choi::StaircaseSide::Low, 0);
    const choi::Angle at(3, Rational(2));
    const choi::Angle begin(3, Rational(2, 3));
    const choi::Angle ordinary(3, Rational(3, 4));
    const choi::DoubleStaircase rotation(M, 3);
    const auto end = rotation.end();
    bool ok = rotation.start() == begin && end.t.is_rational();
    choi::DoubleStaircase ds(M, 3);
    while (ds.peek() && *ds.peek() < at) ds.process_next();
    const bool is_event = ds.peek() && *ds.peek() == at;
    ds.clear_changes();
    while (ds.peek() && *ds.peek() == at) ds.process_next();
    ok = ok && is_event && ds.has_step_changes();

    auto report = [&](const char* name, const choi::Angle& cut, SupportAtCut support,
                      BoxAtCut geometry = BoxAtCut::Isolated) {
        choi::Family f;
        f.id = {0};
        f.anchors = {anchor};
        const Rational t = cut.t.rational_value();
        const Rational width(1, 4);
        const RealRoot area(Rational(width * width / (1 + t * t)));
        // Put a corner on the interior of x=0 at the cut. The other corners
        // are on or just inside that wall. Shift the touching side outwards
        // quadratically, so the box is outside P on either side of the cut.
        f.rect = [t, width, geometry](int q) {
            using choi::operator+;
            const auto p = choi::local_lin(Point(geometry == BoxAtCut::Outside ? -1 : 0, 1), q);
            const choi::Poly shift = geometry == BoxAtCut::FeasibleNearby ? choi::Poly{}
                                            : choi::Poly{-t * t, 2 * t, Rational(-1)};
            const int c = ((q % 4) + 4) % 4;
            auto x = p.X, y = p.Y;
            if (c == 0) x = x + shift;
            if (c == 1) y = choi::operator-(y, shift);
            if (c == 2) x = choi::operator-(x, shift);
            if (c == 3) y = y + shift;
            const choi::Poly w{width}, minus_w{-width};
            const auto L = c == 0 || c == 3 ? x : x + minus_w;
            const auto B = c == 2 || c == 3 ? y : y + minus_w;
            return std::array<choi::Frac, 4>{choi::frac(L), choi::frac(B), choi::frac(L + w), choi::frac(B + w)};
        };
        f.conditions = [t, chart = cut.q](int q) {
            return q == chart ? std::vector<choi::Poly>{{-t * t, 2 * t, Rational(-1)}}
                          : std::vector<choi::Poly>{{Rational(-1)}};
        };
        auto gen = [&](const choi::DoubleStaircase& S, const choi::Angle&, std::vector<choi::Family>& out) {
            if (support == SupportAtCut::Retained ||
                (support == SupportAtCut::Inserted && !(S.now() < cut)) ||
                (support == SupportAtCut::Invalidated && S.now() < cut))
                out.push_back(f);
        };
        bool updated = false;
        auto update = [&](const choi::DoubleStaircase& S, const choi::Angle&, choi::FamilyChanges& changes) {
            if (!(S.now() == cut)) return;
            updated = true;
            if (support == SupportAtCut::Inserted) changes.families.push_back(f);
            if (support == SupportAtCut::Invalidated) changes.invalidated.push_back(anchor);
        };
        log << name;
        auto check = [&](const std::vector<choi::LocalMaxF>& out) {
            const bool found = out.size() == 1 && out[0].th == cut && out[0].endpoint &&
                               out[0].side == 0 && out[0].area == area;
            ok = (geometry == BoxAtCut::Isolated ? found : out.empty()) && ok;
            log << '\t' << (found ? "point" : out.empty() ? "absent" : "unexpected");
        };
        const choi::FamilyEngine incremental(M, 3, gen, update);
        if (support != SupportAtCut::Retained) ok = ok && updated;
        check(incremental.maxima());
        const choi::FamilyEngine recompute(M, 3, gen, update, true);
        check(recompute.maxima());
        updated = false;
        check(choi::FamilyEngine::run_shared(M, 3, {{gen, update}}).front());
        if (support != SupportAtCut::Retained) ok = ok && updated;
        log << '\n';
    };
    log << "case\tincremental\trecompute\tshared\n";
    report("ordinary cut", ordinary, SupportAtCut::Retained);
    report("retained at step change", at, SupportAtCut::Retained);
    report("inserted at step change", at, SupportAtCut::Inserted);
    report("invalidated at step change", at, SupportAtCut::Invalidated);
    report("rotation start", begin, SupportAtCut::Retained);
    if (end.t.is_rational()) report("rotation end", end, SupportAtCut::Retained);
    report("inserted at hand-over, box feasible nearby", at, SupportAtCut::Inserted, BoxAtCut::FeasibleNearby);
    report("invalidated at hand-over, box feasible nearby", at, SupportAtCut::Invalidated, BoxAtCut::FeasibleNearby);
    report("inserted, box outside at cut", at, SupportAtCut::Inserted, BoxAtCut::Outside);
    return ok;
}

}  // namespace choi_test
