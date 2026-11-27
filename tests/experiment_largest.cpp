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

#include <cstdio>
#include <iostream>

static void run(const std::string& name, const prs_test::Ring& ring) {
    std::printf("POLYGON %s\nRING", name.c_str());
    for (const auto& [x, y] : ring) std::printf(" %.17g %.17g", x, y);
    std::printf("\n");
    std::fflush(stdout);
    try {
        const prs::SimplePolygon P(ring);
        const auto best = choi::largest_rectangles_by_type(P);
        for (const auto& [type, r] : best) std::printf("BEST %s %.17g\n", type.c_str(), r.area.approx());
        for (const auto& [type, r] : best) {
            std::printf("RECT %s", type.c_str());
            for (const auto& [x, y] : r.corners) std::printf(" %.17g %.17g", x.approx(), y.approx());
            std::printf("\n");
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
