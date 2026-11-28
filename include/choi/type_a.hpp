// Largest rectangles of type A (journal Section 3; arXiv Section 3): a determining set of
// exactly two corner contacts at opposite corners, which lie on convex vertices of P
// (Lemma 2). Every LMR of type A is a square (Lemma 4), so it suffices to check every
// square in P with two opposite corners on convex vertices.
//
// Procedure (proof of Lemma 5):
// - build the ray-shooting structure (pedestrian-ray-shooting, Hershberger and Suri);
// - for each convex vertex v, the list L of vertices visible from v, from V(v)
//   (Joe and Simpson, prs::visibility_from_vertex);
// - for each convex v' in L, the square S with diagonal vv'. Each side of S is checked by
//   one ray-shooting query from an endpoint along the side: the side is in P exactly when
//   the ray is at least |vv'|/sqrt 2 long. If all four sides are in P, so is S (P is a
//   simple closed curve), and its area |vv'|^2 / 2 is a candidate.
//
// Every side of S has v or v' as an endpoint, so every query starts at a polygon vertex
// (`shoot_from_vertex`), with the direction w - v to the side's other end w; the side is
// in P exactly when the foot parameter t is at least 1. Coordinates stay rational: the
// other corners are m +- (-d_y, d_x) with m the midpoint and d half the diagonal.
//
// Readings (spec/06_types_A_F.md):
// - each unordered pair {v, v'} is checked once; the proof iterates over v and v' in L(v),
//   which visits each pair twice with the same square;
// - L(v) is read as the vertices on the boundary chain of V(v) other than v, including v's
//   neighbours (the chain's ends). A square on an edge's two ends crosses the edge, so the
//   ray test rejects it; including them changes nothing.
#pragma once

#include "choi/algebraic.hpp"
#include "prs/ray_shooter.hpp"
#include "prs/visibility.hpp"

#include <array>
#include <optional>
#include <vector>

namespace choi {

struct SquareA {
    // The convex vertices at opposite corners, v < w, as indices of the shooter's polygon
    // R.polygon() (stored counterclockwise), not of the caller's ring: they differ for
    // clockwise input (review 3). The corners are exact points.
    int v = -1, w = -1;
    std::array<prs::Point, 4> corner;  // v, c1, w, c2 counterclockwise
    Rational area;
};

struct TypeAResult {
    std::vector<SquareA> squares;  // every square of type A contained in P
    std::optional<Rational> best;  // the largest area, if any
    long pairs = 0, queries = 0;
};

// The square with diagonal from a to b, corners a, c1, b, c2 counterclockwise.
inline std::array<prs::Point, 4> square_on_diagonal(const prs::Point& a, const prs::Point& b) {
    const Rational mx = (a.x + b.x) / 2, my = (a.y + b.y) / 2;
    const Rational dx = (b.x - a.x) / 2, dy = (b.y - a.y) / 2;
    // Corner a is m - d; turning -d by +90 degrees gives (dy, -dx): the corner after a.
    return {a, prs::Point(mx + dy, my - dx), b, prs::Point(mx - dy, my + dx)};
}

// P is the shooter's polygon (stored counterclockwise; vertex indices are the caller's).
inline TypeAResult type_a(const prs::RayShooter& R) {
    const prs::SimplePolygon& P = R.polygon();
    const int n = P.size();
    TypeAResult out;
    // The shooter numbers vertices as the caller's ring; P stores them counterclockwise.
    auto input = [&](int stored) { return P.input_index(stored); };
    for (int v = 0; v < n; ++v) {
        if (P.is_reflex(v)) continue;
        const auto V = prs::visibility_from_vertex(P, v);
        for (const auto& s : V.chain) {
            const int w = s.vertex;
            if (w < 0 || w == v || w < v || P.is_reflex(w)) continue;  // each pair once
            ++out.pairs;
            const auto c = square_on_diagonal(P.vertex(v), P.vertex(w));
            bool inside = true;
            // Sides v-c1, v-c2 from v; w-c1, w-c2 from w.
            for (int from : {v, w}) {
                const prs::Point& a = P.vertex(from);
                for (int k : {1, 3}) {
                    if (!inside) break;
                    ++out.queries;
                    const prs::Hit h =
                        R.shoot_from_vertex(input(from), prs::Point(c[k].x - a.x, c[k].y - a.y));
                    inside = h.t >= 1;
                }
            }
            if (!inside) continue;
            const Rational d2 = (P.vertex(w).x - P.vertex(v).x) * (P.vertex(w).x - P.vertex(v).x) +
                                (P.vertex(w).y - P.vertex(v).y) * (P.vertex(w).y - P.vertex(v).y);
            SquareA sq{v, w, c, d2 / 2};
            if (!out.best || sq.area > *out.best) out.best = sq.area;
            out.squares.push_back(std::move(sq));
        }
    }
    return out;
}

}  // namespace choi
