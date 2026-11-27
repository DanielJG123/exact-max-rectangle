// Prints, for each test polygon, its ring (exact doubles) and our largest area per type, for
// tools/compare_projectmir.py, which compares them with ProjectMIR. Not part of the suite.
//
// Output, per polygon:
//   POLYGON <name>
//   RING x0 y0 x1 y1 ...
//   BEST <type> <area>        (one line per type found)
#include "choi/largest.hpp"
#include "notched_ring.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <optional>

static void run(const std::string& name, const prs_test::Ring& ring) {
    std::printf("POLYGON %s\nRING", name.c_str());
    for (const auto& [x, y] : ring) std::printf(" %.17g %.17g", x, y);
    std::printf("\n");
    std::fflush(stdout);
    // CHOI_LARGEST_MODE: unset, BEST per type (largest_by_type); "fast", LARGEST only
    // (largest(), pruned, spec/08); "check", both, and the largest values must be equal.
    static const std::string mode = std::getenv("CHOI_LARGEST_MODE") ? std::getenv("CHOI_LARGEST_MODE") : "";
    try {
        const prs::SimplePolygon P(ring);
        std::optional<choi::RealRoot> full;
        if (mode != "fast") {
            const auto t0 = std::chrono::steady_clock::now();
            for (const auto& [type, area] : choi::largest_by_type(P)) {
                std::printf("BEST %s %.17g\n", type.c_str(), area.approx());
                if (!full || area > *full) full = area;
            }
            if (!mode.empty())
                std::fprintf(stderr, "%s: by type %.2f s\n", name.c_str(),
                             std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        }
        if (!mode.empty()) {
            const auto t0 = std::chrono::steady_clock::now();
            const auto L = choi::largest(P);
            const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (L) std::printf("LARGEST %s %.17g\n", L->type.c_str(), L->area.approx());
            std::fprintf(stderr, "%s: largest %.2f s (F evaluated %ld, pruned %ld)\n", name.c_str(), secs, L ? L->f_evaluated : 0L,
                         L ? L->f_pruned : 0L);
            if (mode == "check") {
                const bool same = full.has_value() == L.has_value() && (!full || *full == L->area);
                std::printf("CHECK %s\n", same ? "same" : "DIFFERENT");
            }
        }
    } catch (const std::exception& e) {
        std::printf("ERROR %s\n", e.what());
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
        return 0;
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
}
