// General position (issue #3, spec/03 3.27, general_position.hpp).
// - The two corpus floor plans with four vertices on one wall line: collinear_triple finds a
//   triple, and every public entry point throws GeneralPositionError (not a failure deep in
//   the solvers, nor an answer).
// - A collinear triple that is not consecutive, planted in a random star, is found.
// - Polygons in general position are accepted.
// - without_straight_angles: a star with the midpoint of every edge added (a ring the polygon
//   class rejects) gives back the star exactly, and so the same largest rectangle.
#include "choi/general_position.hpp"
#include "choi/largest.hpp"
#include "polygons.hpp"

#include <iostream>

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

int main() {
    // Corpus cases G3-01-rebate-collinear and G3-02-setbacks-same-line.
    const std::vector<std::vector<std::pair<double, double>>> plans = {
        {{0, 0}, {25.4, 0}, {25.4, 10.7}, {16.9, 10.7}, {16.9, 8.6}, {11.3, 8.6}, {11.3, 10.7}, {0, 10.7}},
        {{0, 0}, {30, 0}, {30, 8}, {24, 8}, {24, 11}, {6, 11}, {6, 8}, {0, 8}}};
    for (size_t k = 0; k < plans.size(); ++k) {
        const std::string name = "floor plan " + std::to_string(k);
        const prs::SimplePolygon P(ring_of(plans[k]));
        const auto t = choi::collinear_triple(P);
        check(t.has_value(), name + ": no collinear triple found");
        if (t) {
            const auto& V = P.vertices();
            auto at = [&](int input) { return V[static_cast<size_t>(P.reversed() ? P.size() - 1 - input : input)]; };
            check(prs::orient(at((*t)[0]), at((*t)[1]), at((*t)[2])) == 0, name + ": the reported triple is not collinear");
        }
        check(throws_general_position([&] { choi::largest_rectangle(P); }), name + ": largest_rectangle does not reject it");
        check(throws_general_position([&] { choi::largest(P, nullptr, 2); }), name + ": largest does not reject it");
        check(throws_general_position([&] { choi::largest_rectangles_by_type(P); }), name + ": largest_rectangles_by_type does not reject it");
        check(throws_general_position([&] { choi::largest_all(P); }), name + ": largest_all does not reject it");
    }
    // A collinear triple that is not consecutive: vertices 2, 4 and 5 on the line y = 2, around
    // a notch. The polygon class accepts it (it checks consecutive triples only).
    {
        const prs::SimplePolygon P(ring_of({{0, 0}, {6, 0}, {6, 2}, {4, 0.5}, {2, 2}, {0, 2}}));
        const auto t = choi::collinear_triple(P);
        check(t && *t == std::array<int, 3>{2, 4, 5}, "the notch's collinear triple 2, 4, 5 is not reported");
        check(throws_general_position([&] { choi::largest_rectangle(P); }), "notch: largest_rectangle does not reject it");
    }
    // General position: accepted.
    for (unsigned seed : {901u, 902u, 903u}) {
        const prs::SimplePolygon P(ring_of(prs_test::star(10, seed, 0.3)));
        check(!choi::collinear_triple(P).has_value(), "star " + std::to_string(seed) + ": a collinear triple reported");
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
