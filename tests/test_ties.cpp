// Exact ties (issue #6, spec/03 3.23): every largest rectangle, once each, in canonical order.
//
// On polygons symmetric about the x-axis, the mirror image (x, y) -> (x, -y) of a largest
// rectangle is a largest rectangle too, so a largest rectangle that is not itself symmetric
// comes with a distinct tied partner. For each polygon:
// - largest_rectangles(P) (the full solver) is nonempty, of one area, strictly increasing in
//   canonical order (so no rectangle twice), and each rectangle is in canonical form;
// - the mirror image of each listed rectangle is listed;
// - largest_all(P) (pruned) with 1 thread and with several equals that list exactly (types,
//   areas and corners), and largest_rectangle(P) and largest(P) are its first entry.
// At least one polygon must have two or more tied rectangles, or the test does not test ties.
//
//   test_ties [polygons, default 6] [threads, default 4] [first polygon, default 0]
// (the suite runs polygons 0 to 2 and 3 to 5 as two entries; each half has a polygon with ties)
#include "choi/largest.hpp"

#include <cmath>
#include <iostream>
#include <random>

static long failures = 0, checks = 0;
static void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 30) std::cerr << "FAILED: " << what << "\n";
}

// A star polygon symmetric about the x-axis: vertices on the x-axis at angles 0 and pi, and k
// pairs at angles +-a_i (a_i increasing in (0, pi)) with random radii. Consecutive angles differ
// by less than pi, so the polygon is simple. Coordinates are dyadic, so the mirror image is
// exact.
static std::vector<prs::Point> mirror_star(int k, unsigned seed) {
    std::mt19937_64 g(seed);
    auto uniform = [&](double a, double b) { return a + (b - a) * (static_cast<double>(g() >> 11) * 0x1p-53); };
    auto dyadic = [](double v) { return std::ldexp(std::round(std::ldexp(v, 20)), -20); };
    std::vector<double> ang, rad;
    for (int i = 0; i < k; ++i) ang.push_back((i + uniform(0.2, 0.8)) * 3.14159265358979323846 / k);
    for (int i = 0; i < k; ++i) rad.push_back(uniform(0.35, 1.0));
    std::vector<prs::Point> ring;
    ring.emplace_back(prs::exact(dyadic(uniform(0.6, 1.0))), prs::exact(0.0));
    for (int i = 0; i < k; ++i)
        ring.emplace_back(prs::exact(dyadic(rad[i] * std::cos(ang[i]))), prs::exact(dyadic(rad[i] * std::sin(ang[i]))));
    ring.emplace_back(prs::exact(dyadic(-uniform(0.6, 1.0))), prs::exact(0.0));
    for (int i = k - 1; i >= 0; --i)
        ring.emplace_back(prs::exact(dyadic(rad[i] * std::cos(ang[i]))), prs::exact(-dyadic(rad[i] * std::sin(ang[i]))));
    return ring;
}

static choi::RealRoot neg(const choi::RealRoot& x) {
    choi::RealRoot r = x;
    qqbar_neg(r.raw(), r.raw());
    return r;
}

// The mirror image (x, y) -> (x, -y), counterclockwise again, in canonical form.
static choi::Rectangle mirrored(const choi::Rectangle& r) {
    choi::Rectangle m = r;
    for (int i = 0; i < 4; ++i) m.corners[i] = {r.corners[3 - i].first, neg(r.corners[3 - i].second)};
    return choi::largest_detail::canonical(m);
}

static bool same_list(const std::vector<choi::Rectangle>& a, const std::vector<choi::Rectangle>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i].type != b[i].type || a[i].area != b[i].area || choi::largest_detail::compare_corners(a[i], b[i]) != 0)
            return false;
    return true;
}

int main(int argc, char** argv) {
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 6;
    const int threads = argc > 2 ? std::atoi(argv[2]) : 4;
    const int first = argc > 3 ? std::atoi(argv[3]) : 0;
    int with_ties = 0;
    for (int s = first; s < polygons; ++s) {
        const int k = 4 + s % 3;
        const std::string name = "mirror_star(" + std::to_string(k) + ", " + std::to_string(800 + s) + ")";
        const prs::SimplePolygon P(mirror_star(k, 800 + s));
        const auto full = choi::largest_rectangles(P);
        check(!full.empty(), name + ": no largest rectangle");
        if (full.empty()) continue;
        for (size_t i = 0; i < full.size(); ++i) {
            check(full[i].area == full[0].area, name + ": the listed areas differ");
            check(choi::largest_detail::compare_corners(choi::largest_detail::canonical(full[i]), full[i]) == 0,
                  name + ": a rectangle is not in canonical form");
            if (i > 0) check(choi::largest_detail::compare_corners(full[i - 1], full[i]) < 0, name + ": not strictly in canonical order");
            const auto m = mirrored(full[i]);
            bool found = false;
            for (const auto& r : full) found = found || choi::largest_detail::compare_corners(r, m) == 0;
            check(found, name + ": the mirror image of a largest rectangle is not listed");
        }
        with_ties += full.size() >= 2;
        const auto one = choi::largest_all(P, nullptr, 1), many = choi::largest_all(P, nullptr, threads);
        check(same_list(full, one), name + ": largest_all with 1 thread differs from largest_rectangles");
        check(same_list(full, many), name + ": largest_all with " + std::to_string(threads) + " threads differs from largest_rectangles");
        const auto first = choi::largest_rectangle(P);
        const auto fast = choi::largest(P, nullptr, threads);
        check(first && same_list({*first}, {full[0]}), name + ": largest_rectangle is not the first listed");
        const auto reference = choi::largest_rectangle_full(P);  // the full per-type solver (issue #53)
        check(reference && same_list({*reference}, {full[0]}), name + ": largest_rectangle_full is not the first listed");
        check(fast && same_list({*fast}, {full[0]}), name + ": largest is not the first listed");
        std::cout << name << ": " << full.size() << " largest rectangle(s) of area " << full[0].area.approx() << ", types";
        for (const auto& r : full) std::cout << " " << r.type;
        std::cout << "\n";
    }
    check(polygons <= first || with_ties > 0, "no polygon has two tied largest rectangles");
    std::cout << "test_ties: " << with_ties << " of " << polygons - first << " polygons with ties; " << checks << " checks, " << failures
              << " failures\n";
    return failures == 0 ? 0 : 1;
}
