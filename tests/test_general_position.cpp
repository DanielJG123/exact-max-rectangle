// Collinear-input public support and general-position helpers (issues #3, #82, #83; spec/03 3.27, 3.39).
// - Public entry points (largest_rectangle, largest, largest_rectangles, largest_rectangles_by_type,
//   largest_all) accept non-consecutive collinear polygons directly without AllowCollinearScope:
//   the two corpus floor plans, their 3-4-5 rotations, lattice 26 and 38, a non-consecutive notch,
//   an oblique collinear wall, an H-shape with exact ties, a pinched flush-edge box and its 3-4-5
//   rotation, and a two-room polygon with an isolated pinched tie.
// - Explicit general-position helpers (collinear_triple, require_general_position) continue to
//   identify and report collinear triples accurately.
// - without_straight_angles: a star with the midpoint of every edge added (a ring the polygon
//   class rejects) gives back the star exactly, and so the same largest rectangle.
#include "choi/general_position.hpp"
#include "choi/largest.hpp"
#include "polygons.hpp"

#include <iostream>
#include <optional>

static long failures = 0, checks = 0;
static void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 30) std::cerr << "FAILED: " << what << "\n";
}

static std::vector<prs::Point> ring_of(const std::vector<std::pair<double, double>>& r) {
    std::vector<prs::Point> out;
    for (const auto& [x, y] : r) out.emplace_back(prs::exact(x), prs::exact(y));
    return out;
}

static std::vector<prs::Point> rotate_345(const std::vector<prs::Point>& ring) {
    const choi::Rational c(3, 5), s(4, 5);
    std::vector<prs::Point> out;
    out.reserve(ring.size());
    for (const auto& p : ring) out.emplace_back(c * p.x - s * p.y, s * p.x + c * p.y);
    return out;
}

static bool same_optima(const std::vector<choi::Rectangle>& a, const std::vector<choi::Rectangle>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i].type != b[i].type || a[i].area != b[i].area ||
            choi::largest_detail::compare_corners(a[i], b[i]) != 0)
            return false;
    return true;
}

template <class F>
static bool throws_general_position(F f) {
    try {
        f();
    } catch (const choi::GeneralPositionError&) {
        return true;
    } catch (...) {
        return false;
    }
    return false;
}

static void check_collinear_public(const std::string& name, const std::vector<prs::Point>& ring,
                                   std::optional<choi::Rational> expected_area = std::nullopt,
                                   std::optional<size_t> expected_ties = std::nullopt,
                                   bool check_all_entry_points = false) {
    const prs::SimplePolygon P(ring);
    check(choi::collinear_triple(P).has_value(), name + ": expected collinear triple");
    check(throws_general_position([&] { choi::require_general_position(P); }),
          name + ": require_general_position did not throw");

    // Public entry points accept collinear inputs directly (without AllowCollinearScope).
    const long inv_before = choi::largest_detail::invalid_candidates().load();
    const auto full = choi::largest_rectangles(P);
    const auto fast2 = choi::largest_all(P, nullptr, 2);
    const long inv_delta = choi::largest_detail::invalid_candidates().load() - inv_before;

    check(!full.empty() && !fast2.empty(), name + ": public solver returned empty");
    if (full.empty() || fast2.empty()) return;

    check(same_optima(full, fast2), name + ": largest_all(2) differs from largest_rectangles");
    check(inv_delta == 0, name + ": unexpected invalid candidates rejected (" + std::to_string(inv_delta) + ")");

    if (check_all_entry_points) {
        const auto one = choi::largest_rectangle(P);
        const auto fast_one = choi::largest(P, nullptr, 1);
        const auto by_type = choi::largest_rectangles_by_type(P);
        check(one.has_value() && fast_one.has_value() && !by_type.empty(), name + ": single/by_type entry point empty");
        if (one && fast_one) {
            check(one->area == full[0].area && choi::largest_detail::compare_corners(*one, full[0]) == 0,
                  name + ": largest_rectangle differs from canonical first");
            check(fast_one->area == full[0].area && choi::largest_detail::compare_corners(*fast_one, full[0]) == 0,
                  name + ": largest differs from canonical first");
        }
    }

    if (expected_area) {
        check(full[0].area == choi::RealRoot(*expected_area),
              name + ": area " + std::to_string(full[0].area.approx()) + " != expected " +
                  std::to_string(choi::RealRoot(*expected_area).approx()));
    }
    if (expected_ties) {
        check(full.size() == *expected_ties,
              name + ": tie count " + std::to_string(full.size()) + " != expected " + std::to_string(*expected_ties));
    }

    // Reversed (clockwise) input must produce the exact same canonical list.
    const prs::SimplePolygon Prev(std::vector<prs::Point>(ring.rbegin(), ring.rend()));
    check(same_optima(full, choi::largest_all(Prev, nullptr, 2)), name + ": clockwise input produced different optima");
}

int main() {
    // Corpus cases G3-01-rebate-collinear (exact area 218.44) and G3-02-setbacks-same-line (exact area 240).
    const std::vector<prs::Point> g301 = {
        {0, 0},
        {choi::Rational(254, 10), 0},
        {choi::Rational(254, 10), choi::Rational(107, 10)},
        {choi::Rational(169, 10), choi::Rational(107, 10)},
        {choi::Rational(169, 10), choi::Rational(86, 10)},
        {choi::Rational(113, 10), choi::Rational(86, 10)},
        {choi::Rational(113, 10), choi::Rational(107, 10)},
        {0, choi::Rational(107, 10)},
    };
    const std::vector<prs::Point> g302 = {
        {0, 0}, {30, 0}, {30, 8}, {24, 8}, {24, 11}, {6, 11}, {6, 8}, {0, 8},
    };
    for (const auto& [name, ring, area] :
         std::vector<std::tuple<std::string, std::vector<prs::Point>, choi::Rational>>{
             {"G3-01-rebate-collinear", g301, choi::Rational(21844, 100)},
             {"G3-01-rot345", rotate_345(g301), choi::Rational(21844, 100)},
             {"G3-02-setbacks-same-line", g302, choi::Rational(240)},
             {"G3-02-rot345", rotate_345(g302), choi::Rational(240)},
         }) {
        const prs::SimplePolygon P(ring);
        const auto t = choi::collinear_triple(P);
        check(t.has_value(), name + ": no collinear triple found");
        if (t) {
            const auto& V = P.vertices();
            auto at = [&](int input) { return V[static_cast<size_t>(P.reversed() ? P.size() - 1 - input : input)]; };
            check(prs::orient(at((*t)[0]), at((*t)[1]), at((*t)[2])) == 0,
                  name + ": the reported triple is not collinear");
        }
        check_collinear_public(name, ring, area, 1, name == "G3-01-rebate-collinear");
    }

    // Lattice 26 (16.68 = 417/25) and Lattice 38 (8): classic collinear stress fixtures.
    check_collinear_public("lattice-26",
                           {{5, 1}, {2, 2}, {0, 1}, {0, 3}, {-3, 4}, {-4, 1}, {-2, -1}, {0, -2}, {1, -4}, {3, -2}, {3, 0}},
                           choi::Rational(417, 25), 1);
    check_collinear_public("lattice-38",
                           {{1, 0}, {1, 3}, {0, 5}, {-1, 4}, {-1, 1}, {-4, 2}, {-3, 0}, {-1, -2}, {0, -1}, {2, -4}, {2, -2}, {3, -1}},
                           choi::Rational(8), 1);

    // A collinear triple that is not consecutive: vertices 2, 4 and 5 on the line y = 2, around
    // a notch.
    {
        const auto notch = ring_of({{0, 0}, {6, 0}, {6, 2}, {4, 0.5}, {2, 2}, {0, 2}});
        const prs::SimplePolygon P(notch);
        const auto t = choi::collinear_triple(P);
        check(t && *t == std::array<int, 3>{2, 4, 5}, "the notch's collinear triple 2, 4, 5 is not reported");
        check_collinear_public("notch", notch);
    }

    // Oblique (non-axis-aligned) collinear wall, H-shape with exact ties, isolated flush-edge
    // collinear box (+ 3-4-5 rotation), and a two-room polygon with an isolated pinched tie.
    check_collinear_public("oblique-collinear-wall",
                           {{0, 0}, {10, 0}, {10, 7}, {7, 7}, {6, 8}, {5, 5}, {2, 2}, {-1, 3}});
    check_collinear_public(
        "H-shape-exact-ties",
        {{0, 0}, {2, 0}, {2, 4}, {6, 4}, {6, 0}, {8, 0}, {8, 10}, {6, 10}, {6, 6}, {2, 6}, {2, 10}, {0, 10}},
        choi::Rational(20), 2);
    {
        const std::vector<prs::Point> pinched = {
            {0, 0}, {3, 0}, {3, -1}, {4, -1}, {4, 0}, {10, 0},
            {10, 2}, {11, 2}, {11, 3}, {10, 3}, {10, 6},
            {7, 6}, {7, 7}, {6, 7}, {6, 6}, {0, 6},
            {0, 4}, {-1, 4}, {-1, 3}, {0, 3},
        };
        check_collinear_public("pinched-flush-box", pinched, choi::Rational(60), 1);
        check_collinear_public("pinched-flush-box-rot345", rotate_345(pinched), choi::Rational(60), 1);
    }
    check_collinear_public(
        "two-room-pinched-tie",
        {{0, 0}, {10, 0}, {10, 2}, {12, 2}, {12, 0}, {22, 0}, {22, 6}, {12, 6}, {12, 3}, {10, 3},
         {10, 6}, {6, 6}, {6, 7}, {5, 7}, {5, 6}, {0, 6}, {0, 4}, {-1, 4}, {-1, 3}, {0, 3}},
        choi::Rational(60), 2);

    // General position: accepted by require_general_position.
    for (unsigned seed : {901u, 902u, 903u}) {
        const prs::SimplePolygon P(ring_of(prs_test::star(10, seed, 0.3)));
        check(!choi::collinear_triple(P).has_value(), "star " + std::to_string(seed) + ": a collinear triple reported");
        check(!throws_general_position([&] { choi::require_general_position(P); }),
              "star " + std::to_string(seed) + ": require_general_position threw");
    }

    // Straight angles.
    {
        const auto star = ring_of(prs_test::star(8, 904, 0.3));
        std::vector<prs::Point> padded;
        for (size_t i = 0; i < star.size(); ++i) {
            const auto& p = star[i];
            const auto& q = star[(i + 1) % star.size()];
            padded.push_back(p);
            padded.emplace_back((p.x + q.x) / 2, (p.y + q.y) / 2);
        }
        bool rejected = false;
        try {
            const prs::SimplePolygon raw(padded);
        } catch (const std::exception&) {
            rejected = true;
        }
        check(rejected, "the padded ring is accepted by the polygon class (the helper would not be needed)");
        const auto cleaned = choi::without_straight_angles(padded);
        check(cleaned == star, "without_straight_angles does not give back the star");
        const prs::SimplePolygon A(star), B(cleaned);
        const auto ra = choi::largest_rectangle(A), rb = choi::largest_rectangle(B);
        check(ra && rb && ra->area == rb->area && ra->type == rb->type && ra->corners == rb->corners,
              "different largest rectangles after removing straight angles");
    }
    std::cout << "test_general_position: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
