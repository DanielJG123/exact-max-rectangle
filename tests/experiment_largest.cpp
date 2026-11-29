// Prints, for each test polygon, its ring (exact doubles) and our largest area per type, for
// tools/compare_projectmir.py, which compares them with ProjectMIR. Not part of the suite.
//
// Output, per polygon:
//   POLYGON <name>
//   RING x0 y0 x1 y1 ...
//   BEST <type> <area>        (one line per type found)
//   RECT <type> x0 y0 x1 y1 x2 y2 x3 y3   (its corners, counterclockwise, rounded to double)
#include "choi/largest.hpp"
#include "notched_ring.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <optional>

// Exit status: nonzero if any polygon raised an error or a check differed (review 5).
static int errors = 0, differences = 0;

static void run(const std::string& name, const prs_test::Ring& ring) {
    std::printf("POLYGON %s\nRING", name.c_str());
    for (const auto& [x, y] : ring) std::printf(" %.17g %.17g", x, y);
    std::printf("\n");
    std::fflush(stdout);
    // CHOI_LARGEST_MODE: unset, BEST and RECT per type; "fast", LARGEST only
    // (largest(), pruned, spec/08); "check", both, comparing the full solver's complete list of
    // tied optima (largest_rectangles) with largest_all's: areas, types and corners.
    static const std::string mode = std::getenv("CHOI_LARGEST_MODE") ? std::getenv("CHOI_LARGEST_MODE") : "";
    // CHOI_THREADS: threads for largest() (default 1; 0: all hardware threads).
    static const int threads = std::getenv("CHOI_THREADS") ? std::atoi(std::getenv("CHOI_THREADS")) : 1;
    try {
        const prs::SimplePolygon P(ring);
        // Default (and "check"): every type's largest rectangle (largest_rectangles_by_type).
        std::vector<choi::Rectangle> full;  // largest_rectangles: every tied optimum, canonical order
        if (mode != "fast") {
            const auto t0 = std::chrono::steady_clock::now();
            const auto all = choi::largest_rectangles_by_type_all(P);
            for (const auto& [type, list] : all) std::printf("BEST %s %.17g\n", type.c_str(), list.front().area.approx());
            for (const auto& [type, list] : all) {
                std::printf("RECT %s", type.c_str());
                for (const auto& [x, y] : list.front().corners) std::printf(" %.17g %.17g", x.approx(), y.approx());
                std::printf("\n");
            }
            if (mode == "check") full = choi::largest_detail::overall_optima(all);
            if (!mode.empty())
                std::fprintf(stderr, "%s: by type %.2f s\n", name.c_str(),
                             std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        }
        // "fast" and "check": the pruned largest() (spec/08).
        if (!mode.empty()) {
            const auto t0 = std::chrono::steady_clock::now();
            choi::LargestStats st;
            const auto Ls = choi::largest_all(P, &st, threads);
            const std::optional<choi::Rectangle> L = Ls.empty() ? std::nullopt : std::optional<choi::Rectangle>(Ls.front());
            const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (L) std::printf("LARGEST %s %.17g\n", L->type.c_str(), L->area.approx());
            std::fprintf(stderr, "%s: largest %.2f s (F evaluated %ld, pruned %ld; setup %.2f, A-E %.2f, F generate %.2f, evaluate %.2f; seed %.6g in %.4f s)\n",
                         name.c_str(), secs, st.f_evaluated, st.f_pruned, st.setup_seconds, st.a_to_e_seconds, st.f_generate_seconds,
                         st.f_evaluate_seconds, st.seed_area, st.seed_seconds);
            if (mode == "check") {
                std::string verdict = "same";
                if (full.size() != Ls.size()) verdict = "DIFFERENT number of tied optima";
                for (size_t i = 0; i < full.size() && verdict == "same"; ++i) {
                    if (full[i].area != Ls[i].area) verdict = "DIFFERENT area";
                    else if (full[i].type != Ls[i].type) verdict = "DIFFERENT type";
                    else if (full[i].corners != Ls[i].corners) verdict = "DIFFERENT corners";
                }
                std::printf("CHECK %s\n", verdict.c_str());
                if (verdict != "same") ++differences;
            }
        }
    } catch (const std::exception& e) {
        std::printf("ERROR %s\n", e.what());
        ++errors;
    }
    std::fflush(stdout);
}

int main(int argc, char** argv) {
    // With a file argument: polygons from it ("POLYGON <name>" then "RING x0 y0 x1 y1 ...").
    if (argc > 1 && !std::isdigit(static_cast<unsigned char>(argv[1][0]))) {
        std::FILE* f = std::fopen(argv[1], "r");
        if (!f) return 2;
        char buf[1 << 16];
        std::string name;
        while (std::fgets(buf, sizeof buf, f)) {
            std::string line(buf);
            if (line.rfind("POLYGON ", 0) == 0) {
                name = line.substr(8);
                while (!name.empty() && (name.back() == '\n' || name.back() == '\r')) name.pop_back();
            } else if (line.rfind("RING", 0) == 0) {
                prs_test::Ring ring;
                const char* p = buf + 4;
                char* end;
                for (;;) {
                    const double x = std::strtod(p, &end);
                    if (end == p) break;
                    p = end;
                    const double y = std::strtod(p, &end);
                    p = end;
                    ring.emplace_back(x, y);
                }
                run(name, ring);
            }
        }
        std::fclose(f);
        return errors || differences ? 1 : 0;
    }
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 8;
    for (int s = 0; s < polygons; ++s) {
        prs_test::Ring ring;
        std::string name;
        switch (s % 4) {
            case 0: ring = choi_test::notched(1 + (s / 4) % 2, 300 + s), name = "notched"; break;
            case 1: ring = prs_test::star(10 + 2 * (s / 4 % 3), 300 + s, 0.05), name = "star"; break;
            case 2: ring = prs_test::comb(1 + s / 4 % 2, 300 + s), name = "comb"; break;
            default: ring = prs_test::spiral(2 + s / 4 % 2, 300 + s), name = "spiral"; break;
        }
        run(std::to_string(s) + " " + name, ring);
    }
    return errors || differences ? 1 : 0;
}
