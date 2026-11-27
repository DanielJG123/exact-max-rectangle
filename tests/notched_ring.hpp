#pragma once

#include "polygons.hpp"

#include <random>

namespace choi_test {

inline prs_test::Ring notched(int m, unsigned seed) {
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

}  // namespace choi_test
