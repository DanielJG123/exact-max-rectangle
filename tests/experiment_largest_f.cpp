// experiment_largest with type F added (branch types-f-wip): largest_by_type (A to E) plus
// the largest area TypeF::run() reports. A local copy, so main's largest.hpp is unchanged
// until F is merged. Not part of the suite.
//
// Output, per polygon:
//   POLYGON <name>
//   RING x0 y0 x1 y1 ...
//   BEST <type> <area>        (one line per type found)
#include "choi/largest.hpp"
#include "choi/type_f.hpp"
#include "polygons.hpp"

#include <cstdio>
#include <iostream>
#include <random>

static prs_test::Ring notched(int m, unsigned seed) {
    std::mt19937_64 g(seed);
    std::uniform_real_distribution<double> jit(-0.03, 0.03), depth(0.15, 0.45);
    prs_test::Ring r;
    const double cx[4] = {-1, 1, 1, -1}, cy[4] = {-1, -1, 1, 1};
    for (int k = 0; k < 4; ++k) {
        const double ax = cx[k], ay = cy[k], bx = cx[(k + 1) % 4], by = cy[(k + 1) % 4];
        const double nx = -(by - ay) / 2, ny = (bx - ax) / 2;
        r.emplace_back(ax + jit(g), ay + jit(g));
        for (int j = 0; j < m; ++j) {
            const double s0 = (j + 0.25) / m, s1 = (j + 0.5) / m, s2 = (j + 0.75) / m;
            const double d = depth(g);
            r.emplace_back(ax + s0 * (bx - ax) + jit(g) / 3, ay + s0 * (by - ay) + jit(g) / 3);
            r.emplace_back(ax + s1 * (bx - ax) + d * nx + jit(g), ay + s1 * (by - ay) + d * ny + jit(g));
            r.emplace_back(ax + s2 * (bx - ax) + jit(g) / 3, ay + s2 * (by - ay) + jit(g) / 3);
        }
    }
    return r;
}

static void run(const std::string& name, const prs_test::Ring& ring) {
    std::printf("POLYGON %s\nRING", name.c_str());
    for (const auto& [x, y] : ring) std::printf(" %.17g %.17g", x, y);
    std::printf("\n");
    std::fflush(stdout);
    try {
        const prs::SimplePolygon P(ring);
        auto best = choi::largest_by_type(P);
        try {
            prs::Options opt;
            opt.check_simple = false;
            const prs::RayShooter R(P.vertices(), opt);
            choi::TypeF F(R);
            for (const auto& c : F.run()) choi::keep_best(best, "F", c.area);
        } catch (const std::exception& e) {
            std::printf("ERROR F: %s\n", e.what());
        }
        for (const auto& [type, area] : best) std::printf("BEST %s %.17g\n", type.c_str(), area.approx());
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
            case 0: ring = notched(1 + (s / 4) % 2, 300 + s), name = "notched"; break;
            case 1: ring = prs_test::star(10 + 2 * (s / 4 % 3), 300 + s, 0.05), name = "star"; break;
            case 2: ring = prs_test::comb(1 + s / 4 % 2, 300 + s), name = "comb"; break;
            default: ring = prs_test::spiral(2 + s / 4 % 2, 300 + s), name = "spiral"; break;
        }
        run(std::to_string(s) + " " + name, ring);
    }
}
