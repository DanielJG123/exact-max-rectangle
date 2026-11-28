#pragma once

#include "polygons.hpp"

#include <cmath>
#include <cstdint>
#include <random>

namespace choi_test {

// A uniform double in [a, b) from a 64-bit Mersenne Twister, the same on every platform.
// std::uniform_real_distribution is implementation-defined (libc++ and libstdc++ give
// different values); this reproduces libstdc++'s, so the polygons below are those the
// tests were written against with MinGW-w64 GCC on Windows.
struct PortableUniform {
    double a, b;
    double operator()(std::mt19937_64& g) const {
        double x = static_cast<double>(g()) / 18446744073709551616.0;  // 2^64
        if (x >= 1) x = std::nextafter(1.0, 0.0);
        return (b - a) * x + a;
    }
};

inline prs_test::Ring notched(int m, unsigned seed) {
    std::mt19937_64 g(seed);
    const PortableUniform jit{-0.03, 0.03}, depth{0.15, 0.45};
    prs_test::Ring r;
    // A point with jitter jit / s on each coordinate. The y offset is drawn first: MinGW-w64
    // GCC evaluated the original emplace_back(x + jit(g), y + jit(g)) right to left (GCC on
    // Linux does not), and naming the draws fixes that order for every compiler.
    auto point = [&](double x, double y, double s) {
        const double jy = jit(g), jx = jit(g);
        r.emplace_back(x + jx / s, y + jy / s);
    };
    const double cx[4] = {-1, 1, 1, -1}, cy[4] = {-1, -1, 1, 1};
    for (int k = 0; k < 4; ++k) {
        const double ax = cx[k], ay = cy[k], bx = cx[(k + 1) % 4], by = cy[(k + 1) % 4];
        const double nx = -(by - ay) / 2, ny = (bx - ax) / 2;
        point(ax, ay, 1);
        for (int j = 0; j < m; ++j) {
            const double s0 = (j + 0.25) / m, s1 = (j + 0.5) / m, s2 = (j + 0.75) / m;
            const double d = depth(g);
            point(ax + s0 * (bx - ax), ay + s0 * (by - ay), 3);
            point(ax + s1 * (bx - ax) + d * nx, ay + s1 * (by - ay) + d * ny, 1);
            point(ax + s2 * (bx - ax), ay + s2 * (by - ay), 3);
        }
    }
    return r;
}

}  // namespace choi_test
