// largest(P, stats, threads) (parallel.hpp, issue #7, spec/03 3.22): the answer must not
// depend on the number of threads or on timing.
// - With 1 thread and with several, the type, the exact area and the exact corners are equal.
//   Several threads run twice, to give a race more than one chance to show.
// - The area and type equal largest_rectangle_full(P)'s (the unpruned solver), as for 1 thread.
// - Only the pruning counters (LargestStats) may differ between thread counts.
//
//   test_parallel [polygons, default 3] [threads, default 8] [only polygon]
#include "choi/largest.hpp"
#include "notched_ring.hpp"
#include "polygons.hpp"

#include <chrono>
#include <iostream>

static long failures = 0, checks = 0;
static void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 30) std::cerr << "FAILED: " << what << "\n";
}

static bool same(const choi::Rectangle& a, const choi::Rectangle& b) {
    if (a.type != b.type || a.area != b.area) return false;
    for (int i = 0; i < 4; ++i)
        if (a.corners[i].first != b.corners[i].first || a.corners[i].second != b.corners[i].second) return false;
    return true;
}

static void check_polygon(const std::string& name, const prs_test::Ring& ring, int max_threads) {
    const prs::SimplePolygon P(ring);
    auto timed = [&](int threads, choi::LargestStats& st) {
        const auto t0 = std::chrono::steady_clock::now();
        auto r = choi::largest(P, &st, threads);
        return std::make_pair(std::move(r), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    };
    choi::LargestStats s1;
    const auto [one, sec1] = timed(1, s1);
    const auto reference = choi::largest_rectangle_full(P);
    check(one.has_value() == reference.has_value(), name + ": 1 thread and largest_rectangle disagree on existence");
    if (one && reference) {
        check(one->area == reference->area, name + ": 1 thread's area is not largest_rectangle's");
        check(one->type == reference->type, name + ": 1 thread's type is not largest_rectangle's");
    }
    std::cout << name << ": 1 thread " << sec1 << " s (F evaluated " << s1.f_evaluated << ", pruned " << s1.f_pruned << ")";
    for (int threads : {3, max_threads, max_threads}) {
        choi::LargestStats st;
        const auto [many, sec] = timed(threads, st);
        const std::string where = name + " with " + std::to_string(threads) + " threads";
        check(one.has_value() == many.has_value(), where + ": existence differs");
        if (one && many) check(same(*one, *many), where + ": the rectangle differs from 1 thread's");
        std::cout << "; " << threads << " threads " << sec << " s";
    }
    if (one) std::cout << "; largest " << one->type << " " << one->area.approx();
    std::cout << "\n";
}

// Issue #101: strictly convex polygons exercise parallel TypeF::generate() when threads > 1
// (tasks is empty), plus the convex area seed. Check largest_all() with 2/4/max_threads against
// 1-thread largest_all() and largest_rectangle_full().
static void check_convex_polygon(const std::string& name, const prs_test::Ring& ring, int max_threads) {
    const prs::SimplePolygon P(ring);
    check(P.strictly_convex(), name + ": expected strictly convex polygon");
    choi::LargestStats s1;
    const auto all1 = choi::largest_all(P, &s1, 1);
    const auto reference = choi::largest_rectangle_full(P);
    check(!all1.empty() == reference.has_value(), name + ": 1-thread largest_all and largest_rectangle_full disagree");
    if (!all1.empty() && reference) {
        check(all1.front().area == reference->area, name + ": 1-thread area differs from largest_rectangle_full");
        check(all1.front().type == reference->type, name + ": 1-thread type differs from largest_rectangle_full");
    }
    for (int threads : {2, 4, max_threads}) {
        choi::LargestStats st;
        const auto all_n = choi::largest_all(P, &st, threads);
        const std::string where = name + " with " + std::to_string(threads) + " threads";
        check(all_n.size() == all1.size(), where + ": optimum count differs from 1 thread");
        for (size_t i = 0; i < std::min(all_n.size(), all1.size()); ++i)
            check(same(all_n[i], all1[i]), where + ": optimum " + std::to_string(i) + " differs from 1 thread");
    }
    std::cout << name << " (convex, n=" << P.size() << "): " << all1.size() << " optima, area "
              << (all1.empty() ? 0.0 : all1.front().area.approx()) << "\n";
}

int main(int argc, char** argv) {
    if (argc > 1 && std::string(argv[1]) == "--convex") {
        const int threads = argc > 2 ? std::atoi(argv[2]) : 8;
        const prs_test::Ring octagon{{-2003, -1998}, {-1997, -2002}, {1995, -2006}, {2005, -1994},
                                     {2001, 1998},   {1999, 2002},   {-1993, 2006}, {-2007, 1994}};
        check_convex_polygon("review 4 octagon", octagon, threads);
        check_convex_polygon("convex(12, 710)", prs_test::convex(12, 710), threads);
        check_convex_polygon("convex(20, 711)", prs_test::convex(20, 711), threads);
        std::cout << "test_parallel (--convex): " << checks << " checks, " << failures << " failures\n";
        return failures == 0 ? 0 : 1;
    }
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 3;
    const int threads = argc > 2 ? std::atoi(argv[2]) : 8;
    const int only_polygon = argc > 3 ? std::atoi(argv[3]) : -1;  // the suite runs one per entry
    for (int s = 0; s < polygons; ++s) {
        if (only_polygon >= 0 && s != only_polygon) continue;
        switch (s % 4) {
            case 0: check_polygon("notched(1, " + std::to_string(700 + s) + ")", choi_test::notched(1, 700 + s), threads); break;
            case 1: check_polygon("star(12, " + std::to_string(700 + s) + ")", prs_test::star(12, 700 + s, 0.05), threads); break;
            case 2: check_polygon("comb(2, " + std::to_string(700 + s) + ")", prs_test::comb(2, 700 + s), threads); break;
            default: check_polygon("spiral(2, " + std::to_string(700 + s) + ")", prs_test::spiral(2, 700 + s), threads); break;
        }
    }
    if (only_polygon < 0) {
        const prs_test::Ring octagon{{-2003, -1998}, {-1997, -2002}, {1995, -2006}, {2005, -1994},
                                     {2001, 1998},   {1999, 2002},   {-1993, 2006}, {-2007, 1994}};
        check_convex_polygon("review 4 octagon", octagon, threads);
        check_convex_polygon("convex(12, 710)", prs_test::convex(12, 710), threads);
        check_convex_polygon("convex(20, 711)", prs_test::convex(20, 711), threads);
    }
    std::cout << "test_parallel: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
