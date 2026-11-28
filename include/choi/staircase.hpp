// The staircase S_theta(u) of a reflex vertex u (Choi, Lee and Ahn, Section 4.1) at a
// fixed orientation theta, exactly.
//
// Coordinates are those of the axes C_theta, rotated by theta counterclockwise. With
// theta = q*pi/2 + phi, 0 <= phi < pi/2 and t = tan(phi), a world point (x, y) is first
// turned by q quarter turns and then mapped to (x + t y, y - t x). This is the rotation
// scaled by 1/cos(phi) > 0, so every order and incidence is preserved; FT is Rational
// for rational t or choi::FieldValue for algebraic t.
//
// Definition (Section 4.1). S(u) is the set of points p in P with p_x <= u_x and
// p_y <= u_y such that the axis-aligned rectangle with diagonal up lies in P but no
// rectangle with diagonal uq does for q with q_x < p_x, q_y < p_y. It runs from the foot
// of the leftward ray, eta-bar(u), to the foot of the downward ray, delta-bar(u).
//
// Construction (`staircase`, the paper's O(n) traversal). The rectangle with diagonal up
// is convex and contains u, so it lies in P exactly when it lies in the visibility
// polygon V(u): only the part of the boundary visible from u shapes S(u). The boundary of
// V(u) from eta-bar(u) counterclockwise to delta-bar(u) lies in the quadrant and runs
// monotonically in angle around u, and so does the staircase. A new chain point
// therefore either is dominated by the staircase's last vertex t (then v_x < t_x and it
// is ignored), or removes a suffix of the staircase and is appended: the paper's rules,
// with every change at the end. V(u) takes O(n) (Joe and Simpson), the traversal O(n).
// The proof is in spec/03 (reading R3). On the raw boundary of P the same rules fail
// where a spike or dip hidden from u turns back in angle.
//
// Reference (`staircase_by_sweep`: an O(n log n) sweep, then a labelling of its k nodes
// with the chain's vertices in O(nk), so O(n^2) at worst; it is only a test reference, and
// the production traversal labels nodes as it makes them). At height h the staircase is at
// L(h) = sup{ b_x : b on the chain of P from eta-bar(u) to delta-bar(u), h < b_y < u_y }.
// L changes only at chain-vertex heights; between two consecutive heights the nearest
// wall is one chain edge, kept as the rightmost element of a balanced tree of the edges
// crossing the current height. The tests check the two constructions against each other.
//
// Requirements: theta is not an event angle for u. No vertex lies on u's horizontal
// (vertical) line between u and the leftward (downward) foot (hidden ones behind a foot are
// fine), two extremal vertices are never at the same height (the
// sweep checks this for every chain vertex), and the leftward and downward rays from u
// enter P. Otherwise DegenerateInput is raised.
#pragma once

#include "prs/polygon.hpp"
#include "prs/visibility.hpp"

#include <algorithm>
#include <set>
#include <string>
#include <vector>

namespace choi {

template <class FT>
struct LocalPoint {
    FT x, y;
};

// Coordinates in the axes C_theta for theta = quadrant*pi/2 + atan(t), 0 <= t.
template <class FT>
LocalPoint<FT> local_coordinates(const prs::Point& p, int quadrant, const FT& t) {
    FT X(p.x), Y(p.y);
    for (int k = 0; k < quadrant; ++k) {
        FT nx = Y, ny = -X;
        X = nx;
        Y = ny;
    }
    return {X + t * Y, Y - t * X};
}

enum class Piece { Horizontal, Vertical, Oblique };

template <class FT>
struct StaircaseNode {
    LocalPoint<FT> p;
    Piece incoming = Piece::Horizontal;  // segment from the previous node
    int edge = -1;                       // polygon edge of an oblique incoming segment
    int vertex = -1;                     // polygon vertex at this node, if any
};

// A step (a, b) between consecutive extremal vertices (Section 4.1). An endpoint is a
// polygon vertex, or left_foot / down_foot.
struct Step {
    static constexpr int left_foot = -1, down_foot = -2;
    int a, b;
    int oblique = -1;  // edge of the oblique segment ob(a, b), -1 for a type (A) step
};

template <class FT>
struct Staircase {
    int u = -1;
    std::vector<StaircaseNode<FT>> nodes;  // from eta-bar(u) to delta-bar(u)
    int left_edge = -1, down_edge = -1;    // edges holding the two feet
    std::vector<Step> steps;
};

namespace detail {
[[noreturn]] inline void degenerate(const std::string& why) { throw prs::DegenerateInput("staircase: " + why); }

// What both constructions share: the vertices in C_theta, the quadrant check, and the feet
// eta-bar(u) = (lx, u_y) on edge le and delta-bar(u) = (u_x, dy) on edge de.
template <class FT>
struct Prepared {
    std::vector<LocalPoint<FT>> V;
    int le = -1, de = -1;
    FT lx, dy;
};

template <class FT>
Prepared<FT> prepare(const prs::SimplePolygon& P, int u, int quadrant, const FT& t) {
    const int n = P.size();
    Prepared<FT> R;
    auto& V = R.V;
    V.reserve(n);
    for (int i = 0; i < n; ++i) V.push_back(local_coordinates(P.vertex(i), quadrant, t));
    const FT ux = V[u].x, uy = V[u].y;
    // The closed lower-left quadrant at u must lie in P near u, so that rectangles hang
    // from u (for the double staircase this is theta in the paper's interval I): neither
    // edge at u points into it, and its diagonal direction is interior.
    {
        const auto& a = V[P.next(u)];
        const auto& b = V[P.prev(u)];
        for (const auto* w : {&a, &b})
            if (sgn(FT(w->x - ux)) <= 0 && sgn(FT(w->y - uy)) <= 0)
                detail::degenerate("an edge at u enters the lower-left quadrant");
        const FT Ax = a.x - ux, Ay = a.y - uy, Bx = b.x - ux, By = b.y - uy;
        const FT dx(-1), dy(-1);
        const int ca = sgn(FT(Ax * dy - Ay * dx)), cb = sgn(FT(dx * By - dy * Bx));
        const bool inside = P.is_reflex(u) ? !(ca <= 0 && cb <= 0) : (ca > 0 && cb > 0);
        if (!inside) detail::degenerate("the lower-left quadrant at u is outside the polygon");
    }
    // Feet: nearest crossing of the leftward (downward) ray with an edge not at u.
    // A vertex on a ray's line is degenerate only if no edge blocks the ray before it: the
    // nearest such vertex (hx, hy) is compared with the foot after the loop (review 2).
    int le = -1, de = -1;
    FT lx, dy, hx, hy;
    bool on_h = false, on_v = false;
    for (int i = 0; i < n; ++i) {
        const int j = P.next(i);
        if (i == u || j == u) continue;
        const auto& a = V[i];
        const auto& b = V[j];
        const int sa = sgn(FT(a.y - uy)), sb = sgn(FT(b.y - uy));
        if (sa == 0 || sb == 0) {
            for (const auto* w : {&a, &b})
                if (sgn(FT(w->y - uy)) == 0 && sgn(FT(w->x - ux)) < 0 && (!on_h || sgn(FT(w->x - hx)) > 0)) {
                    hx = w->x;
                    on_h = true;
                }
        } else if (sa != sb) {
            const FT x = a.x + (uy - a.y) * (b.x - a.x) / (b.y - a.y);
            if (sgn(FT(x - ux)) < 0 && (le < 0 || sgn(FT(x - lx)) > 0)) {
                le = i;
                lx = x;
            }
        }
        const int ta = sgn(FT(a.x - ux)), tb = sgn(FT(b.x - ux));
        if (ta == 0 || tb == 0) {
            for (const auto* w : {&a, &b})
                if (sgn(FT(w->x - ux)) == 0 && sgn(FT(w->y - uy)) < 0 && (!on_v || sgn(FT(w->y - hy)) > 0)) {
                    hy = w->y;
                    on_v = true;
                }
        } else if (ta != tb) {
            const FT y = a.y + (ux - a.x) * (b.y - a.y) / (b.x - a.x);
            if (sgn(FT(y - uy)) < 0 && (de < 0 || sgn(FT(y - dy)) > 0)) {
                de = i;
                dy = y;
            }
        }
    }
    if (on_h && (le < 0 || sgn(FT(hx - lx)) >= 0)) detail::degenerate("a vertex on u's horizontal line");
    if (on_v && (de < 0 || sgn(FT(hy - dy)) >= 0)) detail::degenerate("a vertex on u's vertical line");
    if (le < 0 || de < 0) detail::degenerate("a ray from u has no foot");
    R.le = le;
    R.de = de;
    R.lx = lx;
    R.dy = dy;
    return R;
}

// Steps between consecutive extremal vertices of labelled nodes.
template <class FT>
void extract_steps(Staircase<FT>& S) {
    const auto& N = S.nodes;
    std::vector<int> ext{0};
    for (size_t i = 1; i + 1 < N.size(); ++i)
        if (N[i].vertex >= 0) ext.push_back(static_cast<int>(i));
    ext.push_back(static_cast<int>(N.size()) - 1);
    for (size_t k = 0; k + 1 < ext.size(); ++k) {
        Step s;
        s.a = k == 0 ? Step::left_foot : N[ext[k]].vertex;
        s.b = k + 2 == ext.size() ? Step::down_foot : N[ext[k + 1]].vertex;
        for (int i = ext[k] + 1; i <= ext[k + 1]; ++i)
            if (N[i].incoming == Piece::Oblique) {
                if (s.oblique >= 0 && s.oblique != N[i].edge) degenerate("a step with two oblique segments");
                s.oblique = N[i].edge;
            }
        S.steps.push_back(s);
    }
}
}  // namespace detail

template <class FT>
Staircase<FT> staircase_by_sweep(const prs::SimplePolygon& P, int u, int quadrant, const FT& t) {
    const int n = P.size();
    auto pre = detail::prepare(P, u, quadrant, t);
    const auto& V = pre.V;
    const FT ux = V[u].x, uy = V[u].y;
    const int le = pre.le, de = pre.de;
    const FT lx = pre.lx, dy = pre.dy;
    Staircase<FT> S;
    S.u = u;
    S.left_edge = le;
    S.down_edge = de;
    // The chain eta-bar(u), V[le+1], ..., V[de], delta-bar(u), as edges with their indices.
    struct ChainEdge {
        LocalPoint<FT> a, b;
        int edge;
    };
    std::vector<ChainEdge> chain;
    std::vector<int> chain_vertices;
    {
        LocalPoint<FT> cur{lx, uy};
        int e = le;
        while (e != de) {
            const int w = P.next(e);
            chain.push_back({cur, V[w], e});
            chain_vertices.push_back(w);
            cur = V[w];
            e = w;
            if (static_cast<int>(chain.size()) > n) detail::degenerate("chain does not reach the down foot");
        }
        chain.push_back({cur, LocalPoint<FT>{ux, dy}, de});
    }
    // Heights of the slabs: u_y, every chain vertex strictly between, and delta-bar_y.
    std::vector<FT> levels{uy};
    for (int w : chain_vertices) {
        const FT& h = V[w].y;
        if (sgn(FT(h - uy)) < 0 && sgn(FT(h - dy)) > 0) levels.push_back(h);
    }
    levels.push_back(dy);
    std::sort(levels.begin() + 1, levels.end() - 1, [](const FT& a, const FT& b) { return sgn(FT(a - b)) > 0; });
    for (size_t k = 0; k + 1 < levels.size(); ++k)
        if (sgn(FT(levels[k] - levels[k + 1])) == 0) detail::degenerate("two chain vertices at the same height");

    auto& N = S.nodes;
    N.push_back({LocalPoint<FT>{lx, uy}, Piece::Horizontal, -1, -1});
    auto append = [&](const LocalPoint<FT>& p, Piece kind, int edge) {
        const auto& q = N.back().p;
        if (sgn(FT(p.x - q.x)) == 0 && sgn(FT(p.y - q.y)) == 0) return;
        N.push_back({p, kind, edge, -1});
    };
    // Chain edges that cross the band left of u, with their upper and lower endpoints. Inside
    // the band no chain edge crosses x = u_x (the segment from u down to delta-bar(u) is in
    // P), so the side of an edge is decided at any height where it is in the band.
    struct Active {
        LocalPoint<FT> hi, lo;
        const ChainEdge* e;
    };
    std::vector<Active> act;
    for (const auto& e : chain) {
        const bool up = sgn(FT(e.a.y - e.b.y)) > 0;
        const LocalPoint<FT>& h = up ? e.a : e.b;
        const LocalPoint<FT>& l = up ? e.b : e.a;
        if (sgn(FT(h.y - l.y)) == 0) continue;  // horizontal: never the wall on an open slab
        const FT top = sgn(FT(h.y - uy)) > 0 ? uy : h.y, bot = sgn(FT(l.y - dy)) < 0 ? dy : l.y;
        if (sgn(FT(top - bot)) <= 0) continue;  // misses the band
        const FT y = (top + bot) / FT(2);
        const FT x = l.x + (y - l.y) * (h.x - l.x) / (h.y - l.y);
        if (sgn(FT(x - ux)) < 0) act.push_back({h, l, &e});
    }
    // Left-to-right order of edges crossing the current sweep height. Chain edges do not
    // cross, so one orientation test against the edge that starts higher decides it.
    struct Less {
        bool operator()(const Active* e, const Active* f) const {
            if (e == f) return false;
            auto side = [](const Active* g, const LocalPoint<FT>& p) {  // > 0: p right of g (g directed down)
                return sgn(FT((g->lo.x - g->hi.x) * (p.y - g->hi.y) - (g->lo.y - g->hi.y) * (p.x - g->hi.x)));
            };
            if (sgn(FT(e->hi.x - f->hi.x)) == 0 && sgn(FT(e->hi.y - f->hi.y)) == 0) return side(f, e->lo) < 0;
            if (sgn(FT(e->hi.y - f->hi.y)) < 0) {
                int s = side(f, e->hi);
                if (s == 0) s = side(f, e->lo);
                return s < 0;
            }
            int s = side(e, f->hi);
            if (s == 0) s = side(e, f->lo);
            return s > 0;
        }
    };
    std::set<const Active*, Less> status;
    std::vector<const Active*> by_top, by_bot;
    for (const auto& a : act) {
        by_top.push_back(&a);
        by_bot.push_back(&a);
    }
    std::sort(by_top.begin(), by_top.end(), [](const Active* a, const Active* b) { return sgn(FT(a->hi.y - b->hi.y)) > 0; });
    std::sort(by_bot.begin(), by_bot.end(), [](const Active* a, const Active* b) { return sgn(FT(a->lo.y - b->lo.y)) > 0; });
    size_t it_top = 0, it_bot = 0;

    FT m = lx;  // running maximum of the chain's x above the current height
    for (size_t k = 0; k + 1 < levels.size(); ++k) {
        const FT& hi = levels[k];
        const FT& lo = levels[k + 1];
        // Update the active edges for the slab (lo, hi): remove edges ending at or above hi,
        // insert edges starting at or above hi.
        while (it_bot < by_bot.size() && sgn(FT(by_bot[it_bot]->lo.y - hi)) >= 0) status.erase(by_bot[it_bot++]);
        while (it_top < by_top.size() && sgn(FT(by_top[it_top]->hi.y - hi)) >= 0) {
            const Active* a = by_top[it_top++];
            if (sgn(FT(a->lo.y - hi)) < 0) status.insert(a);
        }
        // The nearest wall on this slab: the rightmost active chain edge left of u.
        if (status.empty()) detail::degenerate("no wall on a slab");
        const ChainEdge* wall = (*status.rbegin())->e;
        auto x_at = [&](const FT& h) {
            return FT(wall->a.x + (h - wall->a.y) * (wall->b.x - wall->a.x) / (wall->b.y - wall->a.y));
        };
        const FT xh = x_at(hi), xl = x_at(lo);
        if (sgn(FT(xh - m)) > 0) {  // a vertex at height hi sticks out: horizontal step to it
            append({m, hi}, Piece::Vertical, -1);
            append({xh, hi}, Piece::Horizontal, -1);
            m = xh;
        }
        if (sgn(FT(xl - m)) > 0) {  // the wall runs right of m on part of the slab: oblique
            if (sgn(FT(xh - m)) < 0) {
                const FT h = hi + (m - xh) * (lo - hi) / (xl - xh);  // where the wall reaches x = m
                append({m, h}, Piece::Vertical, -1);
            }
            append({xl, lo}, Piece::Oblique, wall->edge);
            m = xl;
        }
    }
    append({m, dy}, Piece::Vertical, -1);
    append({ux, dy}, Piece::Horizontal, -1);
    // Label polygon vertices lying at nodes.
    for (auto& node : N)
        for (int w : chain_vertices)
            if (sgn(FT(node.p.x - V[w].x)) == 0 && sgn(FT(node.p.y - V[w].y)) == 0) node.vertex = w;
    detail::extract_steps(S);
    return S;
}

// The traversal with V(u) given: the maintained staircase passes the event map's V(u)
// (Section 4.2 stores it) instead of computing it again. `vis` must be
// prs::visibility_from_vertex(P, u).
template <class FT>
Staircase<FT> staircase(const prs::SimplePolygon& P, const prs::VisibilityPolygon& vis, int u, int quadrant,
                        const FT& t) {
    using LP = LocalPoint<FT>;
    auto pre = detail::prepare(P, u, quadrant, t);
    const LP U = pre.V[u];
    const FT &ux = U.x, &uy = U.y;
    Staircase<FT> S;
    S.u = u;
    S.left_edge = pre.le;
    S.down_edge = pre.de;

    // The boundary of V(u): u, s_0, ..., s_m counterclockwise. World coordinates do not
    // depend on theta, so V(u) is shared by all orientations (the event map stores it).
    const auto& ch = vis.chain;
    const int m = static_cast<int>(ch.size());
    std::vector<LP> L;
    L.reserve(ch.size());
    for (const auto& c : ch) L.push_back(local_coordinates(c.p, quadrant, t));
    // The polygon edge holding the segment s_k s_k+1, or -1 for a window.
    auto seg_edge = [&](int k) {
        const auto& a = ch[static_cast<size_t>(k)];
        const auto& b = ch[static_cast<size_t>(k + 1)];
        if (a.vertex >= 0 && (b.vertex == P.next(a.vertex) || b.edge == a.vertex)) return a.vertex;
        if (a.edge >= 0 && (b.vertex == P.next(a.edge) || b.edge == a.edge)) return a.edge;
        return -1;
    };
    // The segments holding the feet: the one crossing u's horizontal line left of u, and the
    // one crossing u's vertical line below u. V(u) is star-shaped from u, so each is unique.
    int i0 = -1, j0 = -1;
    for (int k = 0; k + 1 < m; ++k) {
        const LP &a = L[static_cast<size_t>(k)], &b = L[static_cast<size_t>(k + 1)];
        const int sa = sgn(FT(a.y - uy)), sb = sgn(FT(b.y - uy));
        if (sa * sb < 0 && sgn(FT(a.x + (uy - a.y) * (b.x - a.x) / (b.y - a.y) - ux)) < 0) i0 = k;
        const int ta = sgn(FT(a.x - ux)), tb = sgn(FT(b.x - ux));
        if (ta * tb < 0 && sgn(FT(a.y + (ux - a.x) * (b.y - a.y) / (b.x - a.x) - uy)) < 0) j0 = k;
    }
    if (i0 < 0 || j0 < 0 || j0 < i0 || seg_edge(i0) != pre.le || seg_edge(j0) != pre.de)
        detail::degenerate("the feet are not on the boundary of V(u) in order");

    // The chain eta-bar(u), s_i0+1, ..., s_j0, delta-bar(u).
    struct ChainPoint {
        LP p;
        int vertex;
    };
    std::vector<ChainPoint> pts{{LP{pre.lx, uy}, -1}};
    std::vector<int> edges;
    for (int k = i0 + 1; k <= j0; ++k) {
        pts.push_back({L[static_cast<size_t>(k)], ch[static_cast<size_t>(k)].vertex});
        edges.push_back(seg_edge(k - 1));
    }
    pts.push_back({LP{ux, pre.dy}, -1});
    edges.push_back(pre.de);

    auto& N = S.nodes;
    N.push_back({pts[0].p, Piece::Horizontal, -1, -1});
    auto push = [&](const LP& p, Piece kind, int edge, int vertex) {
        auto& b = N.back();
        if (sgn(FT(p.x - b.p.x)) == 0 && sgn(FT(p.y - b.p.y)) == 0) {
            if (vertex >= 0) b.vertex = vertex;
            return;
        }
        N.push_back({p, kind, edge, vertex});
    };
    for (size_t k = 0; k + 1 < pts.size(); ++k) {
        const ChainPoint &A = pts[k], &B = pts[k + 1];
        const int e = edges[k];
        // hi: the upper end (the right one for a horizontal segment); r: the rightmost point.
        const int c = sgn(FT(A.p.y - B.p.y));
        const bool a_hi = c > 0 || (c == 0 && sgn(FT(A.p.x - B.p.x)) >= 0);
        const ChainPoint& hi = a_hi ? A : B;
        const ChainPoint& lo = a_hi ? B : A;
        const bool oblique = c != 0 && sgn(FT(lo.p.x - hi.p.x)) > 0;  // descends to the right
        const LP& r = oblique ? lo.p : hi.p;
        const LP T = N.back().p;
        // v_x < t_x (or level with it): dominated by the last vertex, ignored.
        if (sgn(FT(r.x - T.x)) <= 0) continue;
        // The region the segment dominates is {p : p_y < hi_y, p_x < g(p_y)}, where g(h) is
        // the largest x of the segment at heights >= h. Its upper boundary: the line y = hi_y
        // up to hi, then (if oblique) the segment down to lo.
        auto g = [&](const FT& h) {
            if (oblique && sgn(FT(h - lo.p.y)) > 0)
                return FT(hi.p.x + (h - hi.p.y) * (lo.p.x - hi.p.x) / (lo.p.y - hi.p.y));
            return FT(r.x);
        };
        auto inside = [&](const LP& p) { return sgn(FT(p.y - hi.p.y)) < 0 && sgn(FT(p.x - g(p.y))) < 0; };
        // "Remove the portion of the current staircase violated by v": a suffix.
        bool popped = false;
        StaircaseNode<FT> last;
        while (N.size() > 1 && inside(N.back().p)) {
            last = N.back();
            N.pop_back();
            popped = true;
        }
        if (inside(N.back().p)) detail::degenerate("the left foot is dominated");
        LP X;
        Piece kind = Piece::Vertical;
        int kind_edge = -1;
        const LP F = N.back().p;
        if (popped) {
            // Where the piece F -> last enters the region: on the line y = hi_y left of hi,
            // or on the segment.
            const LP& G = last.p;
            bool have = false;
            FT best;
            if (sgn(FT(F.y - hi.p.y)) >= 0 && sgn(FT(G.y - hi.p.y)) < 0) {
                const FT lam = (F.y - hi.p.y) / (F.y - G.y);
                if (sgn(FT(F.x + lam * (G.x - F.x) - hi.p.x)) <= 0) {
                    best = lam;
                    have = true;
                }
            }
            if (oblique) {
                const FT dx = G.x - F.x, dy = G.y - F.y, ex = lo.p.x - hi.p.x, ey = lo.p.y - hi.p.y;
                const FT den = dx * ey - dy * ex;
                if (sgn(den) != 0) {
                    const FT fx = hi.p.x - F.x, fy = hi.p.y - F.y;
                    const FT lam = (fx * ey - fy * ex) / den, mu = (fx * dy - fy * dx) / den;
                    if (sgn(lam) >= 0 && sgn(FT(lam - 1)) <= 0 && sgn(mu) >= 0 && sgn(FT(mu - 1)) <= 0 &&
                        (!have || sgn(FT(lam - best)) < 0)) {
                        best = lam;
                        have = true;
                    }
                }
            }
            if (!have) detail::degenerate("no entry point into the dominated region");
            X = LP{F.x + best * (G.x - F.x), F.y + best * (G.y - F.y)};
            kind = last.incoming;
            kind_edge = last.edge;
        } else if (sgn(FT(F.x - hi.p.x)) < 0) {
            X = LP{F.x, hi.p.y};  // down from t to hi's height
        } else {  // hi_x <= t_x < r_x, so the segment is oblique: down from t to it
            X = LP{F.x, FT(hi.p.y + (F.x - hi.p.x) * (lo.p.y - hi.p.y) / (lo.p.x - hi.p.x))};
        }
        push(X, kind, kind_edge, -1);
        if (sgn(FT(X.x - hi.p.x)) < 0) push(hi.p, Piece::Horizontal, -1, hi.vertex);
        if (oblique) push(lo.p, Piece::Oblique, e, lo.vertex);
    }
    if (sgn(FT(N.back().p.x - ux)) != 0 || sgn(FT(N.back().p.y - pre.dy)) != 0)
        detail::degenerate("the traversal does not end at the down foot");
    // Two extremal vertices at the same height make the steps ambiguous.
    for (size_t i = 1, prev = 0; i < N.size(); ++i)
        if (N[i].vertex >= 0 || i + 1 == N.size()) {
            if (sgn(FT(N[i].p.y - N[prev].p.y)) == 0) detail::degenerate("two extremal vertices at the same height");
            prev = i;
        }
    detail::extract_steps(S);
    return S;
}

// V(u) computed here, in O(n) (Joe and Simpson).
template <class FT>
Staircase<FT> staircase(const prs::SimplePolygon& P, int u, int quadrant, const FT& t) {
    return staircase(P, prs::visibility_from_vertex(P, u), u, quadrant, t);
}

}  // namespace choi
