// Issue #42: rectangles feasible at an isolated orientation only. Polygons are built around a
// rectangle with a contact on each side and some corners exactly on edges, the construction of
// review 2's witness, so that a rectangle can lose feasibility on both sides of one
// orientation. For each polygon the largest rectangle of the solvers is compared with the
// largest over the pattern reference's local maxima (types B and C to E, singletons
// included) and production types A and F.
//
//   experiment_singletons [polygons] [seed]
//
// Prints one line per polygon (singletons found by the reference, and the two areas) and
// exits nonzero if the solvers' area is below the reference's anywhere.
#include "choi/general_position.hpp"
#include "choi/largest.hpp"
#include "pattern_reference.hpp"

#include <cstdlib>
#include <iostream>
#include <random>

using choi::Rational;
using choi::RealRoot;
using prs::Point;

// A random rational k / den with lo <= k <= hi.
static Rational draw(std::mt19937_64& g, int lo, int hi, int den) {
    std::uniform_int_distribution<int> d(lo, hi);
    return Rational(d(g), den);
}

// The rectangle [0, W] x [0, H], counterclockwise BL, BR, TR, TL. Each side gets a reflex
// contact (a spike pointing into the rectangle's side from outside); each corner either lies
// on an edge through it (slope sign chosen so the edge only touches the rectangle there) or is
// cut off by one outer vertex.
static std::vector<Point> build(std::mt19937_64& g) {
    const Rational W = draw(g, 12, 32, 4), H = draw(g, 8, 24, 4);  // [3, 8] x [2, 6]
    std::bernoulli_distribution coin(0.6);
    const Point C[4] = {{0, 0}, {W, 0}, {W, H}, {0, H}};
    // Outward normals of the sides after corner k: bottom (0,-1), right (1,0), top (0,1), left (-1,0).
    const int nx[4] = {0, 1, 0, -1}, ny[4] = {-1, 0, 1, 0};
    std::vector<Point> ring;
    for (int k = 0; k < 4; ++k) {
        // Corner k.
        if (coin(g)) {
            // Direction (1, s): BL and TR need s < 0, BR and TL s > 0.
            Rational s = draw(g, 1, 6, 3);
            if (k == 0 || k == 2) s = -s;
            const Rational d = draw(g, 1, 3, 8);
            const Point A(C[k].x - d, C[k].y - d * s), B(C[k].x + d, C[k].y + d * s);
            // Counterclockwise, from the previous side's outside to the next side's: BL: A (left)
            // then B (below); BR: A (below) then B (right); TR: B (right) then A (above); TL:
            // B (above) then A (left).
            if (k <= 1) ring.push_back(A), ring.push_back(B);
            else ring.push_back(B), ring.push_back(A);
        } else {
            const Rational d = draw(g, 1, 3, 8);
            const int sx = (k == 0 || k == 3) ? -1 : 1, sy = (k == 0 || k == 1) ? -1 : 1;
            ring.emplace_back(C[k].x + sx * d, C[k].y + sy * d);
        }
        // The side from corner k to corner k + 1, with one contact spike.
        const Point& a = C[k];
        const Point& b = C[(k + 1) % 4];
        const Rational f = draw(g, 3, 7, 10);  // the contact's position along the side
        const Point c(a.x + f * (b.x - a.x), a.y + f * (b.y - a.y));
        const Rational w1 = draw(g, 1, 4, 10), w2 = draw(g, 1, 4, 10), h1 = draw(g, 1, 6, 8), h2 = draw(g, 1, 6, 8);
        const Rational ux = (b.x - a.x) / (k % 2 == 0 ? W : H), uy = (b.y - a.y) / (k % 2 == 0 ? W : H);  // unit along
        ring.emplace_back(c.x - w1 * ux + h1 * nx[k], c.y - w1 * uy + h1 * ny[k]);
        ring.push_back(c);
        ring.emplace_back(c.x + w2 * ux + h2 * nx[k], c.y + w2 * uy + h2 * ny[k]);
    }
    return ring;
}

int main(int argc, char** argv) {
    const int polygons = argc > 1 ? std::atoi(argv[1]) : 20;
    const unsigned seed = argc > 2 ? static_cast<unsigned>(std::atoi(argv[2])) : 42;
    std::mt19937_64 g(seed);
    int done = 0, below = 0, with_single = 0, attempts = 0;
    long singles = 0;
    while (done < polygons && attempts < 50 * polygons) {
        ++attempts;
        const auto ring = build(g);
        std::optional<prs::SimplePolygon> P;
        try {
            P.emplace(ring);
            choi::require_general_position(*P);
        } catch (const std::exception& e) {
            if (std::getenv("CHOI_DEBUG")) std::cerr << "rejected: " << e.what() << "\n";
            continue;  // not simple, or collinear vertices
        }
        ++done;
        const pref::Reference ref(*P);
        std::optional<RealRoot> rbest;
        long here = 0;
        for (int u = 0; u < P->size(); ++u) {
            if (!P->is_reflex(u)) continue;
            for (const pref::Pattern& base : pref::canonical_subtypes())
                for (const pref::Pattern& pl : pref::placements(base))
                    for (const pref::DS& Z : ref.determining_sets(u, pl))
                        for (const auto& m : ref.local_maxima(Z)) {
                            here += m.singleton;
                            if (!rbest || m.area > *rbest) rbest = m.area;
                        }
        }
        const auto by_type = choi::largest_rectangles_by_type(*P);
        for (const char* t : {"A", "F"})
            if (const auto it = by_type.find(t); it != by_type.end() && (!rbest || it->second.area > *rbest)) rbest = it->second.area;
        const auto full = choi::largest_rectangle_full(*P);
        const auto fast = choi::largest(*P, nullptr, 2);
        const bool ok = full && fast && rbest && !(full->area < *rbest) && full->area == fast->area;
        singles += here;
        with_single += here > 0;
        below += !ok;
        std::cout << "polygon " << done << " (n " << P->size() << "): reference singletons " << here << "; reference "
                  << (rbest ? rbest->approx() : 0) << ", solver " << (full ? full->area.approx() : 0) << " "
                  << (full ? full->type : "-") << (ok ? "" : "  BELOW THE REFERENCE") << std::endl;
    }
    std::cout << "experiment_singletons: " << done << " polygons, " << with_single << " with reference singletons (" << singles
              << " in all), " << below << " where the solvers are below the reference\n";
    return below == 0 ? 0 : 1;
}
