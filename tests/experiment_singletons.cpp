// Issue #42: rectangles feasible at an isolated orientation only. Polygons are built around a
// rectangle with a contact on each side and some corners exactly on edges, the construction of
// review 2's witness, so that a rectangle can lose feasibility on both sides of one
// orientation. For each polygon the largest rectangle of the solvers is compared with the
// largest over the pattern reference's local maxima (types B and C to E, singletons
// included) and production types A and F.
//
//   experiment_singletons [polygons] [seed]
//   experiment_singletons --structural [variations]
//
// Prints one line per polygon (singletons found by the reference, and the two areas) and
// exits nonzero if the solvers' area is below the reference's anywhere.
#include "choi/general_position.hpp"
#include "choi/largest.hpp"
#include "pattern_reference.hpp"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>

using choi::Rational;
using choi::RealRoot;
using prs::Point;

// A random rational k / den with lo <= k <= hi.
static Rational draw(std::mt19937_64& g, int lo, int hi, int den) {
    std::uniform_int_distribution<int> d(lo, hi);
    return Rational(d(g), den);
}

// The rectangle [0, W] x [0, H], counterclockwise BL, BR, TR, TL. Each side gets a reflex
// contact (a spike pointing into the rectangle's side from outside); each corner either lies
// on an edge through it (slope sign chosen so the edge only touches the rectangle there) or is
// cut off by one outer vertex.
static std::vector<Point> build(std::mt19937_64& g) {
    const Rational W = draw(g, 12, 32, 4), H = draw(g, 8, 24, 4);  // [3, 8] x [2, 6]
    std::bernoulli_distribution coin(0.6);
    const Point C[4] = {{0, 0}, {W, 0}, {W, H}, {0, H}};
    // Outward normals of the sides after corner k: bottom (0,-1), right (1,0), top (0,1), left (-1,0).
    const int nx[4] = {0, 1, 0, -1}, ny[4] = {-1, 0, 1, 0};
    std::vector<Point> ring;
    for (int k = 0; k < 4; ++k) {
        // Corner k.
        if (coin(g)) {
            // Direction (1, s): BL and TR need s < 0, BR and TL s > 0.
            Rational s = draw(g, 1, 6, 3);
            if (k == 0 || k == 2) s = -s;
            const Rational d = draw(g, 1, 3, 8);
            const Point A(C[k].x - d, C[k].y - d * s), B(C[k].x + d, C[k].y + d * s);
            // Counterclockwise, from the previous side's outside to the next side's: BL: A (left)
            // then B (below); BR: A (below) then B (right); TR: B (right) then A (above); TL:
            // B (above) then A (left).
            if (k <= 1) ring.push_back(A), ring.push_back(B);
            else ring.push_back(B), ring.push_back(A);
        } else {
            const Rational d = draw(g, 1, 3, 8);
            const int sx = (k == 0 || k == 3) ? -1 : 1, sy = (k == 0 || k == 1) ? -1 : 1;
            ring.emplace_back(C[k].x + sx * d, C[k].y + sy * d);
        }
        // The side from corner k to corner k + 1, with one contact spike.
        const Point& a = C[k];
        const Point& b = C[(k + 1) % 4];
        const Rational f = draw(g, 3, 7, 10);  // the contact's position along the side
        const Point c(a.x + f * (b.x - a.x), a.y + f * (b.y - a.y));
        const Rational w1 = draw(g, 1, 4, 10), w2 = draw(g, 1, 4, 10), h1 = draw(g, 1, 6, 8), h2 = draw(g, 1, 6, 8);
        const Rational ux = (b.x - a.x) / (k % 2 == 0 ? W : H), uy = (b.y - a.y) / (k % 2 == 0 ? W : H);  // unit along
        ring.emplace_back(c.x - w1 * ux + h1 * nx[k], c.y - w1 * uy + h1 * ny[k]);
        ring.push_back(c);
        ring.emplace_back(c.x + w2 * ux + h2 * nx[k], c.y + w2 * uy + h2 * ny[k]);
    }
    return ring;
}

// Issue #85: keep a structural-cut probe distinct from the general singleton corpus.
enum class SupportAtCut { Retained, Inserted, Invalidated };

static bool structural_probe() {
    const prs::SimplePolygon P(std::vector<Point>{{0, 0}, {4, 0}, {4, 4}, {2, 1}, {0, 4}});
    const choi::EventMap M(P);
    const auto anchor = choi::vertex_anchor(choi::StaircaseSide::Low, 0);
    const choi::Angle at(3, Rational(2));
    const choi::Angle begin(3, Rational(2, 3));
    const choi::Angle ordinary(3, Rational(3, 4));
    const RealRoot one(Rational(1));
    const choi::DoubleStaircase rotation(M, 3);
    bool ok = rotation.start() == begin;
    choi::DoubleStaircase ds(M, 3);
    while (ds.peek() && *ds.peek() < at) ds.process_next();
    const bool is_event = ds.peek() && *ds.peek() == at;
    ds.clear_changes();
    while (ds.peek() && *ds.peek() == at) ds.process_next();
    ok = ok && is_event && ds.has_step_changes();

    auto report = [&](const char* name, const choi::Angle& cut, SupportAtCut support,
                      bool expect_incremental, bool expect_recompute) {
        choi::Family f;
        f.id = {0};
        f.anchors = {anchor};
        f.rect = [](int) {
            return std::array<choi::Frac, 4>{choi::frac({}), choi::frac({}),
                choi::frac({Rational(1), Rational(0), Rational(1)}), choi::frac({Rational(1)})};
        };
        const Rational t = cut.t.rational_value();
        f.conditions = [t](int q) {
            return q == 3 ? std::vector<choi::Poly>{{-t * t, 2 * t, Rational(-1)}}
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
        std::cout << name;
        for (bool recompute : {false, true}) {
            const choi::FamilyEngine engine(M, 3, gen, update, recompute);
            const auto& out = engine.maxima();
            const bool found = out.size() == 1 && out[0].th == cut && out[0].endpoint &&
                               out[0].side == 0 && out[0].area == one;
            const bool expected = recompute ? expect_recompute : expect_incremental;
            ok = ok && (expected ? found : out.empty());
            std::cout << '\t' << (found ? "point" : out.empty() ? "absent" : "unexpected");
        }
        if (support != SupportAtCut::Retained) ok = ok && updated;
        std::cout << '\n';
    };
    std::cout << "case\tincremental\trecompute\n";
    report("ordinary cut", ordinary, SupportAtCut::Retained, true, true);
    report("retained at step change", at, SupportAtCut::Retained, true, false);
    report("inserted at step change", at, SupportAtCut::Inserted, false, false);
    report("invalidated at step change", at, SupportAtCut::Invalidated, false, false);
    report("rotation start", begin, SupportAtCut::Retained, false, false);
    return ok;
}

static choi::Rectangle canonical_box(const choi::Angle& at, const std::array<choi::FieldValue, 4>& box,
                                     const RealRoot& area, bool mirrored = false) {
    return choi::largest_detail::canonical({"", area, choi::largest_detail::corners(at, box, mirrored)});
}

// Trace generation on the two adjacent open windows, independently of how
// the engine processes singletons at their shared angle.
struct BoundarySupports {
    bool step_changed = false;
    bool before = false;
    bool after = false;
};

static BoundarySupports boundary_supports(const choi::EventMap& M, const pref::DS& Z,
                                          const choi::Angle& target) {
    const int top = Z.sc[pref::T];
    choi::DoubleStaircase ds(M, top);
    choi::TypeB2 b(M.polygon(), top, choi::DeferredFamilies{});
    const auto generate = b.generator();
    auto has_family = [&](const choi::Angle& lo, const choi::Angle& hi) {
        if (!(lo < hi)) return false;
        std::vector<choi::Family> fs;
        generate(ds, choi::angle_between(lo, hi), fs);
        return std::any_of(fs.begin(), fs.end(), [&](const auto& f) {
            return f.id[2] == Z.sc[pref::B] && f.id[3] == Z.sc[pref::R] && f.id[4] == Z.cc[pref::BL];
        });
    };
    choi::Angle prev = ds.start();
    while (const auto at = ds.peek()) {
        const bool match = at->quadrant() == target.quadrant() && at->t == target.t;
        const bool before = match && has_family(prev, *at);
        ds.clear_changes();
        do { ds.process_next(); } while (ds.peek() && *ds.peek() == *at);
        if (match && ds.has_step_changes()) {
            const auto next = ds.peek();
            return {true, before, has_family(*at, next ? *next : ds.end())};
        }
        prev = *at;
    }
    return {};
}

// Perturb the exterior overhangs near TR and TL. BL, the three side contacts, and TR
// stay fixed. A perturbation is useful to this search only if the reference still
// finds the specified B2 singleton at a structural step change.
static bool b2_boundary_probe(int variations, bool rotated) {
    const Rational W(27, 4), H(6), base_area = W * H;
    const Rational scale = rotated ? 13 : 1;
    const choi::Angle target(0, rotated ? Rational(2, 3) : Rational(0));
    const Rational local_width = W * (rotated ? Rational(13, 3) : Rational(1));
    const Rational local_height = H * (rotated ? Rational(13, 3) : Rational(1));
    const std::array<choi::FieldValue, 4> box{
        choi::FieldValue(0), choi::FieldValue(0), choi::FieldValue(local_width), choi::FieldValue(local_height)};
    const RealRoot area(base_area * scale);
    const auto want = canonical_box(target, box, area);
    auto is_target = [&](const choi::Rectangle& r) {
        return r.area == area && choi::largest_detail::compare_corners(r, want) == 0;
    };
    pref::DS Z;
    Z.pattern.subtype = "B2";
    for (int side : {pref::T, pref::R, pref::B}) Z.pattern.sc[side] = 1;
    Z.pattern.cc[pref::BL] = 1;
    Z.cc[pref::BL] = 0;

    long tested = 0, isolated = 0, structural = 0, missed_in_b2 = 0, recovered_in_c = 0, below = 0;
    bool control = false;
    long same_top_c3 = 0, neither_support = 0;
    for (int i = 0; i <= variations; ++i) {
        std::vector<Point> ring{{Rational(-3, 50), Rational(27, 500)}, {Rational(3, 50), Rational(-27, 500)},
            {Rational(1107, 400), 0}, {Rational(177, 25), Rational(-31, 100)},
            {W, Rational(129, 50)}, {Rational(172, 25), Rational(5389, 1000)}, {W, H},
            {Rational(67, 10), Rational(1203, 200)}, {Rational(1809, 400), H},
            {Rational(4, 25), Rational(151, 25)}, {Rational(-4, 25), Rational(159, 25)}};
        Z.sc = {8, 4, 2, -1};
        if (i > 0) {
            Rational dx(5 + i % 9, 100);
            Rational dy(1 + (i - 1) / 9, 200);
            dx.canonicalize();
            dy.canonicalize();
            ring[5].x = W + dx;
            ring[7].y = H + dy;
            if (i % 3 == 1) {
                // Move the TL supporting edge to the rectangle corner.
                const Rational d(4, 25);
                const Rational slope = (i / 3) % 2 == 0 ? 1 : 2;
                ring[9].y = H + slope * d;
                ring[10].y = H - slope * d;
            } else if (i % 3 == 2) {
                // A steep TL edge and shallow BR edge can obstruct the two
                // one-sided C3 continuations at the original top contact.
                const Rational d(4, 25);
                const Rational slope = (i / 3) % 2 == 0 ? 2 : 3;
                ring[9].y = H + slope * d;
                ring[10].y = H - slope * d;
                ring[3] = Point(W - d, -d / 2);
                ring.insert(ring.begin() + 4, Point(W + d, d / 2));
                Z.sc = {9, 5, 2, -1};
            }
        }
        if (rotated)
            for (auto& p : ring) p = Point(3 * p.x - 2 * p.y, 2 * p.x + 3 * p.y);
        const prs::SimplePolygon P(ring);
        if (choi::collinear_triple(P)) continue;
        ++tested;
        const pref::Reference ref(P);
        const auto r = ref.rectangle(Z, target.quadrant());
        if (!ref.feasible_at(Z, r, target.quadrant(), target.t.rational_value())) continue;
        const auto known = ref.local_maxima(Z);
        if (std::none_of(known.begin(), known.end(), [&](const auto& m) {
                return m.singleton && m.th.quadrant() == target.quadrant() && m.th.t == target.t && m.area == area;
            })) continue;
        ++isolated;
        const choi::EventMap M(P);
        const auto support = boundary_supports(M, Z, target);
        if (!support.step_changed) continue;
        ++structural;
        bool any_b2 = false;
        for (bool recompute : {false, true}) {
            const choi::TypeB2 b(M, Z.sc[pref::T], recompute);
            for (const auto& m : b.maxima())
                any_b2 = any_b2 || is_target(canonical_box(m.th, m.box, m.area));
        }
        if (any_b2) continue;
        ++missed_in_b2;
        neither_support += !support.before && !support.after;
        const auto full = choi::largest_rectangle_full(P);
        const auto fast = choi::largest(P);
        std::cout << "variant " << i << (rotated ? " rotated" : " axis-aligned")
                  << ": reference singleton, B2 support " << support.before << '/' << support.after
                  << ", no B2 match, public winner "
                  << (full ? full->type : "none") << ", area "
                  << (full ? full->area.approx() : 0) << ", exact target "
                  << (full && is_target(*full) ? "yes" : "no") << '\n';
        if (!full || !fast || full->area < area || fast->area < area || !(full->area == fast->area)) {
            ++below;
            std::cout << "variant " << i << " PUBLIC MISMATCH against exact feasible area " << (Rational(base_area * scale)).get_d()
                      << ": full " << (full ? full->area.approx() : 0) << ", pruned " << (fast ? fast->area.approx() : 0) << '\n';
            for (const auto& p : ring) std::cout << p.x << ' ' << p.y << '\n';
        }

        const choi::Mirror mirror(P);
        bool found_c = false, found_same_top_c3 = false;
        for (const auto* Q : {&P, &mirror.polygon()}) {
            const bool mirrored = Q != &P;
            const choi::EventMap map(*Q);
            for (int u = 0; u < Q->size(); ++u) {
                if (!Q->is_reflex(u) || !choi::DoubleStaircase::tangent_range(*Q, u)) continue;
                const choi::TypeC c(map, u);
                for (const auto& m : c.maxima()) {
                    if (!is_target(canonical_box(m.th, m.box, m.area, mirrored))) continue;
                    found_c = true;
                    if (!mirrored && u == Z.sc[pref::T] && m.id.front() == choi::cd_detail::C3)
                        found_same_top_c3 = true;
                    if (i == 0 || std::getenv("CHOI_DEBUG")) {
                        std::cout << "variant " << i << " C " << (mirrored ? "mirror" : "original") << " top "
                                  << (mirrored ? mirror.vertex_to_original(u) : u) << ", id";
                        for (int x : m.id) std::cout << ' ' << x;
                        std::cout << ", chart " << m.th.quadrant() << ", t " << m.th.t.approx() << ", side " << m.side << '\n';
                    }
                }
            }
        }
        recovered_in_c += found_c;
        same_top_c3 += found_same_top_c3;
        if (i == 0)
            control = !support.before && !support.after && found_c && full && fast && is_target(*full) && is_target(*fast);
    }
    std::cout << (rotated ? "rotated" : "axis-aligned") << ": " << tested << " general-position inputs, "
              << isolated << " reference B2 singletons, " << structural << " at a step change, "
              << missed_in_b2 << " missed by direct B2 in both modes (" << neither_support
              << " with no support on either side), " << recovered_in_c
              << " recovered by C (" << same_top_c3 << " by C3 at the B2 top), "
              << below << " public mismatches\n";
    return control && below == 0;
}

int main(int argc, char** argv) {
    if (argc > 1 && std::string(argv[1]) == "--structural") {
        const int variations = argc > 2 ? std::atoi(argv[2]) : 0;
        std::cout << std::unitbuf;
        const bool engine = structural_probe();
        const bool axis = b2_boundary_probe(variations, false);
        const bool rotated = b2_boundary_probe(variations, true);
        return engine && axis && rotated ? 0 : 1;
    }
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 20;
    const unsigned seed = argc > 2 ? static_cast<unsigned>(std::atoi(argv[2])) : 42;
    std::mt19937_64 g(seed);
    int done = 0, below = 0, with_single = 0, attempts = 0;
    long singles = 0;
    while (done < polygons && attempts < 50 * polygons) {
        ++attempts;
        const auto ring = build(g);
        std::optional<prs::SimplePolygon> P;
        try {
            P.emplace(ring);
            choi::require_general_position(*P);
        } catch (const std::exception& e) {
            if (std::getenv("CHOI_DEBUG")) std::cerr << "rejected: " << e.what() << "\n";
            continue;  // not simple, or collinear vertices
        }
        ++done;
        const pref::Reference ref(*P);
        std::optional<RealRoot> rbest;
        long here = 0;
        for (int u = 0; u < P->size(); ++u) {
            if (!P->is_reflex(u)) continue;
            for (const pref::Pattern& base : pref::canonical_subtypes())
                for (const pref::Pattern& pl : pref::placements(base))
                    for (const pref::DS& Z : ref.determining_sets(u, pl))
                        for (const auto& m : ref.local_maxima(Z)) {
                            here += m.singleton;
                            if (!rbest || m.area > *rbest) rbest = m.area;
                        }
        }
        const auto by_type = choi::largest_rectangles_by_type(*P);
        for (const char* t : {"A", "F"})
            if (const auto it = by_type.find(t); it != by_type.end() && (!rbest || it->second.area > *rbest)) rbest = it->second.area;
        const auto full = choi::largest_rectangle_full(*P);
        const auto fast = choi::largest(*P, nullptr, 2);
        const bool ok = full && fast && rbest && !(full->area < *rbest) && full->area == fast->area;
        singles += here;
        with_single += here > 0;
        below += !ok;
        std::cout << "polygon " << done << " (n " << P->size() << "): reference singletons " << here << "; reference "
                  << (rbest ? rbest->approx() : 0) << ", solver " << (full ? full->area.approx() : 0) << " "
                  << (full ? full->type : "-") << (ok ? "" : "  BELOW THE REFERENCE") << std::endl;
    }
    std::cout << "experiment_singletons: " << done << " polygons, " << with_single << " with reference singletons (" << singles
              << " in all), " << below << " where the solvers are below the reference\n";
    return below == 0 ? 0 : 1;
}
