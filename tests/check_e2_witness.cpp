// The B3 witness of spec/03 3.18: test_type_b3's second polygon, prs_test::star(12, 201, 0.05),
// has a B3 interval end at u = 3, v = 0, midpoint on edge 9, chart 0, t ~ 0.784204768064571
// (area ~ 0.276649657834557), read as a hand-over to E2 with the bottom-right corner on
// edge 10. TypeE reports that E2 family (id 52 1 0 9 10: top 3, right side contact 0,
// bottom-left corner on edge 9, bottom-right on edge 10) with its largest rectangle at
// t ~ 1.18599542566582.
//
// Here the pattern reference gives that determining set's feasible intervals and local
// maxima, and feasibility is sampled on a fine grid of rational t in chart 0 by the
// reference's test and by an independent one (contacts restated exactly, sides by ray
// shooting in world coordinates).
#include "choi/type_cd.hpp"
#include "pattern_reference.hpp"
#include "polygons.hpp"
#include "prs/ray_shooter.hpp"

#include <cstdio>
#include <iostream>

using choi::Rational;
using choi::RealRoot;

int main() {
    const prs::SimplePolygon P(prs_test::star(12, 201, 0.05));
    const pref::Reference ref(P);
    const prs::RayShooter shooter(P.vertices());
    pref::Pattern e2;
    for (const auto& b : pref::canonical_subtypes())
        if (b.subtype == "E2") e2 = b;
    pref::DS Z;
    bool found = false;
    for (const auto& pl : pref::placements(e2))
        if (pl.sc[pref::T] && pl.sc[pref::R] && pl.cc[pref::BL] && pl.cc[pref::BR]) {
            Z.pattern = pl;
            found = true;
        }
    if (!found) {
        std::cout << "no E2 placement [sc T R; cc BL BR]\n";
        return 1;
    }
    Z.sc = {3, 0, -1, -1};
    Z.cc = {-1, -1, 10, 9};  // TL, TR, BR (edge 10), BL (edge 9)
    std::cout << "DS " << Z.pattern.str() << ": top 3, right 0, BL on edge 9, BR on edge 10\n";
    ref.set_debug(true);
    const auto L = ref.local_maxima(Z);
    ref.set_debug(false);
    std::cout << "reference local maxima:";
    for (const auto& m : L)
        std::cout << " (chart " << m.th.quadrant() << ", t " << m.th.t.approx() << ", area " << m.area.approx() << (m.endpoint ? ", end" : "")
                  << ")";
    std::cout << "\n";
    // Fine grid in chart 0 around the witness and TypeE's maximum.
    const int q = 0;
    const auto r = ref.rectangle(Z, q);
    auto independent = [&](const Rational& t) {
        std::optional<Rational> s[4];
        for (int j = 0; j < 4; ++j)
            if (!(s[j] = pref::eval(r.S[j], t))) return false;
        const Rational &T = *s[pref::T], &R = *s[pref::R], &B = *s[pref::B], &Lv = *s[pref::L];
        if (!(Lv < R && B < T)) return false;
        auto loc = [&](int w) { return choi::local_coordinates(P.vertex(w), q, t); };
        const auto u = loc(3), v = loc(0);
        if (u.y != T || !(Lv < u.x && u.x < R)) return false;
        if (v.x != R || !(B < v.y && v.y < T)) return false;
        for (const auto& [e, cx, cy] : {std::make_tuple(9, Lv, B), std::make_tuple(10, R, B)}) {
            const auto a = loc(e), b = loc(P.next(e));
            if ((b.x - a.x) * (cy - a.y) - (b.y - a.y) * (cx - a.x) != 0) return false;
            if ((cx - a.x) * (b.x - a.x) + (cy - a.y) * (b.y - a.y) < 0) return false;
            if ((cx - b.x) * (a.x - b.x) + (cy - b.y) * (a.y - b.y) < 0) return false;
        }
        const prs::Point w[4] = {choi::world_of(Lv, B, q, t), choi::world_of(R, B, q, t), choi::world_of(R, T, q, t),
                                 choi::world_of(Lv, T, q, t)};
        for (int i = 0; i < 4; ++i) {
            try {
                if (!shooter.segment_inside(w[i], w[(i + 1) % 4])) return false;
            } catch (const std::invalid_argument&) {
                return false;
            }
        }
        return true;
    };
    std::cout << "chart 0 grid (t: reference feasible, independent feasible, area):\n";
    int disagreements = 0;
    for (int k = 0; k <= 80; ++k) {
        Rational t = Rational(70, 100) + Rational(k, 100);  // 0.70 .. 1.50
        t.canonicalize();
        const bool f = ref.feasible_at(Z, r, q, t), g = independent(t);
        disagreements += f != g;
        const auto a = pref::eval(ref.area(r), t);
        std::printf("  %.2f %d %d %s\n", t.get_d(), f, g, a ? std::to_string(a->get_d()).c_str() : "-");
    }
    std::cout << "disagreements " << disagreements << "\n";
    {  // At (a rational next to) the witness angle: the E2 rectangle's area, against B3's.
        Rational t("784204768064571/1000000000000000");
        t.canonicalize();
        std::printf("at t = 0.784204768064571: reference feasible %d, independent %d, E2 area %.15f (B3 endpoint area 0.276649657834557)\n",
                    ref.feasible_at(Z, r, q, t), independent(t), pref::eval(ref.area(r), t)->get_d());
    }
    return disagreements == 0 ? 0 : 1;
}
