// The paper's O(n) construction of S_theta(u) (Choi, Lee and Ahn, Section 4.1): traverse
// the boundary counterclockwise from eta-bar(u) to delta-bar(u), keeping the staircase of
// the chain traversed so far, and changing it only at its end.
//
// The paper states the rules for the next vertex v against the last staircase vertex t:
//   v_x >= t_x and v_y <= t_y   append v;
//   v_x <  t_x                  ignore v;
//   v_x >= t_x and v_y >  t_y   remove the portion of the staircase violated by v, append v;
// and if (part of) the edge incident to v is an oblique segment, append it with v.
//
// Two points the paper leaves to the reader are read as follows (see spec/):
//   R1. Only the part of the chain in the quadrant band (delta-bar_y <= y <= u_y, x <= u_x)
//       counts. Points below
//       the down foot never enter the staircase. Edges are clipped to the band, and the
//       clip points are handled like vertices.
//   R2. The rules are applied per chain edge, at the edge's end vertex v. "Remove the
//       portion violated" removes the part of the staircase's end dominated by any point
//       of the edge, not only by v. "Append it with v" appends the edge's visible part,
//       the part right of the staircase's end, together with its first point. So a start
//       vertex that was ignored when it was reached comes back as a corner if its
//       outgoing edge reaches the staircase.
// Every change happens at the staircase's end, so the construction is O(n).
#pragma once

#include "staircase.hpp"

namespace choi {

[[noreturn]] inline void degenerate_traversal() { throw prs::DegenerateInput("staircase traversal: no crossing"); }

template <class FT>
std::vector<StaircaseNode<FT>> staircase_by_traversal(const prs::SimplePolygon& P, const Staircase<FT>& ref,
                                                      int quadrant, const FT& t, bool backward_as_vertex = false) {
    // The feet and the chain are those of `ref` (computed by `staircase`).
    using LP = LocalPoint<FT>;
    const int u = ref.u;
    const LP U = local_coordinates(P.vertex(u), quadrant, t);
    const LP left = ref.nodes.front().p, down = ref.nodes.back().p;
    const FT top = U.y, bottom = down.y;
    std::vector<StaircaseNode<FT>> F{{left, Piece::Horizontal, -1, -1}};
    auto Z = [](const FT& v) { return sgn(v); };

    // Is point (x, y) dominated by some point of segment a-b?
    auto dominated = [&](const LP& a, const LP& b, const LP& p) {
        const LP& hi = Z(FT(a.y - b.y)) >= 0 ? a : b;
        const LP& lo = Z(FT(a.y - b.y)) >= 0 ? b : a;
        if (Z(FT(p.y - hi.y)) > 0) return false;
        FT xmax;  // largest x of the segment's points at height >= p.y
        if (Z(FT(p.y - lo.y)) <= 0) xmax = Z(FT(a.x - b.x)) >= 0 ? a.x : b.x;
        else {
            const FT xs = lo.x + (p.y - lo.y) * (hi.x - lo.x) / (hi.y - lo.y);
            xmax = Z(FT(hi.x - xs)) >= 0 ? hi.x : xs;
        }
        return Z(FT(p.x - xmax)) <= 0;
    };
    // Point where the staircase piece A->B leaves the region dominated by a-b
    // (A not dominated, B dominated). Bisection on exact coordinates is avoided: the
    // boundary of that region is the horizontal line through the segment's top, the
    // segment itself, and the vertical line through its rightmost point; intersect A->B
    // with each and keep the first crossing.
    auto cut = [&](const LP& a, const LP& b, const LP& A, const LP& B) {
        const LP& hi = Z(FT(a.y - b.y)) >= 0 ? a : b;
        const LP& lo = Z(FT(a.y - b.y)) >= 0 ? b : a;
        std::vector<std::pair<LP, LP>> boundary;  // finite stand-ins for the rays
        const FT far = FT(1000000);
        boundary.push_back({LP{FT(A.x - far), hi.y}, hi});
        if (Z(FT(lo.x - hi.x)) > 0) {
            boundary.push_back({hi, lo});
            boundary.push_back({lo, LP{lo.x, FT(lo.y - far)}});
        } else {
            boundary.push_back({hi, LP{hi.x, FT(hi.y - far)}});
        }
        bool have = false;
        FT best;
        LP out;
        for (const auto& [c, d] : boundary) {
            const FT den = (B.x - A.x) * (d.y - c.y) - (B.y - A.y) * (d.x - c.x);
            if (Z(den) == 0) continue;
            const FT lam = ((c.x - A.x) * (d.y - c.y) - (c.y - A.y) * (d.x - c.x)) / den;
            const FT mu = ((c.x - A.x) * (B.y - A.y) - (c.y - A.y) * (B.x - A.x)) / den;
            if (Z(lam) < 0 || Z(FT(lam - 1)) > 0 || Z(mu) < 0 || Z(FT(mu - 1)) > 0) continue;
            if (!have || Z(FT(lam - best)) < 0) {
                best = lam;
                have = true;
                out = LP{A.x + lam * (B.x - A.x), A.y + lam * (B.y - A.y)};
            }
        }
        if (!have) degenerate_traversal();
        return out;
    };
    auto push = [&](const LP& p, Piece kind, int edge) {
        const LP& q = F.back().p;
        if (Z(FT(p.x - q.x)) == 0 && Z(FT(p.y - q.y)) == 0) return;
        F.push_back({p, kind, edge, -1});
    };

    // The chain, edge by edge.
    std::vector<std::pair<std::pair<LP, LP>, int>> chain;
    {
        LP cur = left;
        int e = ref.left_edge;
        while (e != ref.down_edge) {
            const int w = P.next(e);
            const LP V = local_coordinates(P.vertex(w), quadrant, t);
            chain.push_back({{cur, V}, e});
            cur = V;
            e = w;
        }
        chain.push_back({{cur, down}, ref.down_edge});
    }
    for (const auto& [seg, edge] : chain) {
        LP a = seg.first, b = seg.second;
        // R1: clip to the band bottom <= y <= top.
        auto clip = [&](LP& p, const LP& q, const FT& y) {
            p = LP{p.x + (y - p.y) * (q.x - p.x) / (q.y - p.y), y};
        };
        const int ab = Z(FT(a.y - bottom)), bb = Z(FT(b.y - bottom));
        if (ab < 0 && bb < 0) continue;
        if (ab < 0) clip(a, b, bottom);
        if (bb < 0) clip(b, a, bottom);
        const int at = Z(FT(a.y - top)), bt = Z(FT(b.y - top));
        if (at > 0 && bt > 0) continue;
        if (at > 0) clip(a, b, top);
        if (bt > 0) clip(b, a, top);
        // ... and to x <= u_x: points right of u never block a rectangle hanging from u.
        auto clipx = [&](LP& p, const LP& q, const FT& x) {
            p = LP{x, p.y + (x - p.x) * (q.y - p.y) / (q.x - p.x)};
        };
        const int ar = Z(FT(a.x - U.x)), br = Z(FT(b.x - U.x));
        if (ar > 0 && br > 0) continue;
        if (ar > 0) clipx(a, b, U.x);
        if (br > 0) clipx(b, a, U.x);
        // Variant (direction-aware reading): an edge walked right to left contributes only its
        // end vertex, never an oblique segment.
        if (backward_as_vertex && Z(FT(b.x - a.x)) < 0) a = b;
        // R2, "remove the portion violated": pop the dominated end of the staircase.
        if (F.size() > 1 && dominated(a, b, F.back().p)) {
            StaircaseNode<FT> popped = F.back();
            F.pop_back();
            while (F.size() > 1 && dominated(a, b, F.back().p)) {
                popped = F.back();
                F.pop_back();
            }
            if (dominated(a, b, F.back().p)) degenerate_traversal();  // the left foot is never dominated
            const LP c = cut(a, b, F.back().p, popped.p);
            push(c, popped.incoming, popped.edge);
        }
        // R2, "append it with v": the edge's part right of the staircase's end.
        const LP T = F.back().p;
        const LP& r = Z(FT(a.x - b.x)) >= 0 ? a : b;  // rightmost point
        const LP& l = Z(FT(a.x - b.x)) >= 0 ? b : a;
        if (Z(FT(r.x - T.x)) <= 0) continue;  // "v_x < t_x: ignore v"
        if (Z(FT(r.y - l.y)) < 0) {           // descending to the right: oblique
            LP first = l;
            if (Z(FT(l.x - T.x)) < 0) first = LP{T.x, l.y + (T.x - l.x) * (r.y - l.y) / (r.x - l.x)};
            push(LP{T.x, first.y}, Piece::Vertical, -1);
            push(first, Piece::Horizontal, -1);
            push(r, Piece::Oblique, edge);
        } else {  // its rightmost point dominates the rest of it
            push(LP{T.x, r.y}, Piece::Vertical, -1);
            push(r, Piece::Horizontal, -1);
        }
    }
    return F;
}

}  // namespace choi
