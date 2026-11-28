// Brute-force reference for the rectangles of type B (Section 2.2, computed in Sections
// 4.4 to 4.6) with a given reflex vertex u as the side contact (sc) on the top side.
//
// It does not use staircases, the event map or the event queue. It enumerates every
// determining set (DS) Z of the right shape, writes the rectangle Gamma_theta(Z) in each
// chart (theta = q*pi/2 + atan t, local coordinates linear in t) as rational functions
// of t, and finds exactly:
// - the orientations at which Gamma_theta(Z) is feasible: inside P, with its contacts
//   where Z puts them. Feasibility can change only at a root of one of finitely many
//   polynomials (a vertex of P on the line of a side, a corner on the line of an edge, a
//   contact reaching a corner, a degenerate side); it is tested once between consecutive
//   roots, at a rational orientation;
// - the local maxima of the area over the closure of that set: the critical points of
//   the area and the endpoints of the feasible intervals.
//
// Types (Section 2.2): B has an sc on each of the two sides incident to a corner c.
// B1 also has an sc on each of the other two sides. B2 has a corner contact (cc) on the
// corner c' opposite to c and another sc on a side incident to c'. B3 has the cc at c'.
// With u on the top side, every placement of these contacts is a separate pattern:
//   B1                 sc top u, left p, bottom q, right v.
//   B2 c=TR, extra B   sc top u, right v, bottom q, cc bottom-left on e (Figure 4(b)).
//   B2 c=TR, extra L   sc top u, right v, left p, cc bottom-left on e.
//   B2 c=TL, extra B   sc top u, left p, bottom q, cc bottom-right on e.
//   B2 c=TL, extra R   sc top u, left p, right v, cc bottom-right on e.
//   B2 c=BR, c'=TL     sc bottom q, right v, top u (incident to c'), cc top-left on e.
//   B2 c=BL, c'=TR     sc bottom q, left p, top u, cc top-right on e.
//   B3 c=TR            sc top u, right v, cc bottom-left on e (Figure 4(c)).
//   B3 c=TL            sc top u, left p, cc bottom-right on e.
// For B3 the corner on e is not fixed by Z. For a fixed theta the area is a quadratic
// in the corner's position along the line of e, so its maximum over e is at the
// midpoint of pq (Section 4.6) or at an endpoint of e. The reference takes each of the
// three as a separate shape, so the largest B3 area is the largest over the shapes; a
// local maximum of one shape need not be an LMR.
//
// Readings, recorded in spec/03:
// - feasibility is closed: the rectangle may touch the boundary of P, and the endpoints
//   of the feasible intervals (where a contact reaches a corner or another feature
//   touches the rectangle) are included, as the paper includes the endpoints of J;
// - an orientation feasible alone, with infeasible orientations on both sides, is reported
//   as an endpoint maximum (issue #42: it needs a coincidence of two breakpoints, which the
//   checked general position does not exclude). It is tested exactly at its algebraic angle.
#pragma once

#include "choi/algebraic.hpp"
#include "choi/rotation.hpp"
#include "choi/staircase.hpp"
#include "prs/visibility.hpp"

#include <algorithm>
#include <array>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <vector>

namespace bref {

using choi::Angle;
using choi::Frac;
using choi::Poly;
using choi::Rational;
using choi::RealRoot;
using choi::operator+;
using choi::operator-;
using choi::operator*;

enum class Pattern { B1, B2_TR_B, B2_TR_L, B2_TL_B, B2_TL_R, B2_BR, B2_BL, B3_TR, B3_TL };
constexpr int NumPatterns = 9;
inline const char* name(Pattern p) {
    static const char* n[] = {"B1",         "B2 c=TR,B", "B2 c=TR,L", "B2 c=TL,B", "B2 c=TL,R",
                              "B2 c=BR,TL", "B2 c=BL,TR", "B3 c=TR",  "B3 c=TL"};
    return n[static_cast<int>(p)];
}
inline int type_of(Pattern p) { return p == Pattern::B1 ? 1 : (p == Pattern::B3_TR || p == Pattern::B3_TL) ? 3 : 2; }

// B3 shapes: the corner at the midpoint of pq, or at the first or second endpoint of e.
enum class Shape { None, Mid, EndA, EndB };

// A determining set: the sc vertices on each side (-1 when absent), the edge holding the
// cc (-1 when absent), and for B3 the shape.
struct DS {
    Pattern pattern;
    int top = -1, left = -1, bottom = -1, right = -1, edge = -1;
    Shape shape = Shape::None;
    bool operator<(const DS& o) const {
        return std::tie(pattern, top, left, bottom, right, edge, shape) <
               std::tie(o.pattern, o.top, o.left, o.bottom, o.right, o.edge, o.shape);
    }
    bool operator==(const DS& o) const { return !(*this < o) && !(o < *this); }
};

struct LocalMax {
    DS Z;
    Angle th;        // orientation (chart q, t)
    RealRoot area;   // exact area
    bool endpoint;   // an endpoint of a feasible interval (else a critical point)
    bool singleton = false;  // feasible at th alone (issue #42)
};

// --- rational functions of t -------------------------------------------------------

inline Frac fsub(const Frac& a, const Frac& b) {
    if (a.D == b.D) return {a.N - b.N, a.D};
    return {a.N * b.D - b.N * a.D, a.D * b.D};
}
inline Frac fadd(const Frac& a, const Frac& b) {
    if (a.D == b.D) return {a.N + b.N, a.D};
    return {a.N * b.D + b.N * a.D, a.D * b.D};
}
inline Frac fmul(const Frac& a, const Frac& b) { return {a.N * b.N, a.D * b.D}; }
inline Frac fhalf(const Frac& a) { return {a.N, a.D * Poly{Rational(2)}}; }
inline Rational eval(const Poly& p, const Rational& t) {
    Rational r = 0;
    for (auto it = p.rbegin(); it != p.rend(); ++it) r = r * t + *it;
    return r;
}
inline std::optional<Rational> eval(const Frac& f, const Rational& t) {
    const Rational d = eval(f.D, t);
    if (d == 0) return std::nullopt;
    return eval(f.N, t) / d;
}
// The same at an algebraic t (a FieldValue of Q(t)).
inline choi::FieldValue eval(const Poly& p, const choi::FieldValue& t) {
    choi::FieldValue r(0);
    for (auto it = p.rbegin(); it != p.rend(); ++it) r = r * t + choi::FieldValue(*it);
    return r;
}
inline std::optional<choi::FieldValue> eval(const Frac& f, const choi::FieldValue& t) {
    const choi::FieldValue d = eval(f.D, t);
    if (sgn(d) == 0) return std::nullopt;
    return eval(f.N, t) / d;
}
// x on the line through E1, E2 at height Y; y on that line at abscissa X.
inline Frac x_at_height(const choi::LocalLin& E1, const choi::LocalLin& E2, const Frac& Y) {
    const Poly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
    return {E1.X * dY * Y.D + (Y.N - E1.Y * Y.D) * dX, dY * Y.D};
}
inline Frac y_at_x(const choi::LocalLin& E1, const choi::LocalLin& E2, const Frac& X) {
    const Poly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
    return {E1.Y * dX * X.D + (X.N - E1.X * X.D) * dY, dX * X.D};
}

// --- the reference -----------------------------------------------------------------

// The corner (X, Y) on the line through E1, E2, as a polynomial whose sign is that of the
// cross product (E2 - E1) x (C - E1), times X.D Y.D. The reference's own copy, so that it does
// not share production's predicate (issue #44).
inline Poly corner_line(const Frac& X, const Frac& Y, const choi::LocalLin& E1, const choi::LocalLin& E2) {
    const Poly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
    return dX * (Y.N - E1.Y * Y.D) * X.D - dY * (X.N - E1.X * X.D) * Y.D;
}

class Reference {
   public:
    // prune = false: no visibility pruning, independent of prs::visibility_from_vertex
    // (issue #44; slower).
    explicit Reference(const prs::SimplePolygon& P, bool prune = true) : P_(P), n_(P.size()) {
        // Mutual visibility (open segment in the open interior), for pruning: the
        // contacts of a rectangle in P see each other through its interior, and the cc
        // is seen from u, so its edge has a visible part.
        vis_.assign(static_cast<size_t>(n_), std::vector<char>(static_cast<size_t>(n_), prune ? 0 : 1));
        sees_edge_.assign(static_cast<size_t>(n_), std::vector<char>(static_cast<size_t>(n_), prune ? 0 : 1));
        for (int z = 0; z < n_ && prune; ++z) {
            try {
                const auto V = prs::visibility_from_vertex(P, z);
                for (const auto& s : V.chain) {
                    if (s.vertex >= 0) {
                        if (s.vertex != P.next(z) && s.vertex != P.prev(z)) vis_[z][s.vertex] = 1;
                        sees_edge_[z][s.vertex] = 1;
                        sees_edge_[z][P.prev(s.vertex)] = 1;
                    }
                    if (s.edge >= 0) sees_edge_[z][s.edge] = 1;
                }
            } catch (const prs::DegenerateInput&) {  // no pruning from z
                std::fill(vis_[z].begin(), vis_[z].end(), 1);
                std::fill(sees_edge_[z].begin(), sees_edge_[z].end(), 1);
            }
        }
    }

    // Every DS of the pattern with top sc u.
    std::vector<DS> determining_sets(int u, Pattern pat) const {
        std::vector<DS> out;
        if (!P_.is_reflex(u)) return out;
        std::vector<int> R;  // reflex vertices visible from u
        for (int w = 0; w < n_; ++w)
            if (w != u && P_.is_reflex(w) && vis_[u][w]) R.push_back(w);
        std::vector<int> E;  // edges with a part visible from u
        for (int e = 0; e < n_; ++e)
            if (sees_edge_[u][e]) E.push_back(e);
        auto mutual = [&](std::initializer_list<int> ws) {
            std::vector<int> v(ws);
            for (size_t i = 0; i < v.size(); ++i)
                for (size_t j = i + 1; j < v.size(); ++j)
                    if (v[i] == v[j] || !vis_[v[i]][v[j]]) return false;
            return true;
        };
        switch (pat) {
            case Pattern::B1:
                for (int p : R)
                    for (int q : R)
                        for (int v : R)
                            if (mutual({p, q, v})) out.push_back({pat, u, p, q, v, -1});
                break;
            case Pattern::B2_TR_B:
                for (int q : R)
                    for (int v : R)
                        if (mutual({q, v}))
                            for (int e : E) out.push_back({pat, u, -1, q, v, e});
                break;
            case Pattern::B2_TR_L:
                for (int p : R)
                    for (int v : R)
                        if (mutual({p, v}))
                            for (int e : E) out.push_back({pat, u, p, -1, v, e});
                break;
            case Pattern::B2_TL_B:
                for (int p : R)
                    for (int q : R)
                        if (mutual({p, q}))
                            for (int e : E) out.push_back({pat, u, p, q, -1, e});
                break;
            case Pattern::B2_TL_R:
                for (int p : R)
                    for (int v : R)
                        if (mutual({p, v}))
                            for (int e : E) out.push_back({pat, u, p, -1, v, e});
                break;
            case Pattern::B2_BR:
                for (int q : R)
                    for (int v : R)
                        if (mutual({q, v}))
                            for (int e : E) out.push_back({pat, u, -1, q, v, e});
                break;
            case Pattern::B2_BL:
                for (int p : R)
                    for (int q : R)
                        if (mutual({p, q}))
                            for (int e : E) out.push_back({pat, u, p, q, -1, e});
                break;
            case Pattern::B3_TR:
                for (int v : R)
                    for (int e : E)
                        for (Shape s : {Shape::Mid, Shape::EndA, Shape::EndB}) out.push_back({pat, u, -1, -1, v, e, s});
                break;
            case Pattern::B3_TL:
                for (int p : R)
                    for (int e : E)
                        for (Shape s : {Shape::Mid, Shape::EndA, Shape::EndB}) out.push_back({pat, u, p, -1, -1, e, s});
                break;
        }
        return out;
    }

    // The rectangle Gamma(Z) in chart q: left, bottom, right, top as rational functions
    // of t, and the corner that must lie on e (for B2), if any.
    struct Rect {
        Frac L, B, R, T;
        int cc_corner = -1;  // 0 BL, 1 BR, 2 TL, 3 TR
    };
    Rect rectangle(const DS& Z, int q) const {
        auto X = [&](int w) { return choi::frac(choi::local_lin(P_.vertex(w), q).X); };
        auto Y = [&](int w) { return choi::frac(choi::local_lin(P_.vertex(w), q).Y); };
        Rect r;
        r.T = Y(Z.top);
        if (Z.left >= 0) r.L = X(Z.left);
        if (Z.bottom >= 0) r.B = Y(Z.bottom);
        if (Z.right >= 0) r.R = X(Z.right);
        if (Z.edge < 0) return r;
        const auto E1 = choi::local_lin(P_.vertex(Z.edge), q), E2 = choi::local_lin(P_.vertex(P_.next(Z.edge)), q);
        switch (Z.pattern) {
            case Pattern::B2_TR_B: r.L = x_at_height(E1, E2, r.B), r.cc_corner = 0; break;
            case Pattern::B2_TR_L: r.B = y_at_x(E1, E2, r.L), r.cc_corner = 0; break;
            case Pattern::B2_TL_B: r.R = x_at_height(E1, E2, r.B), r.cc_corner = 1; break;
            case Pattern::B2_TL_R: r.B = y_at_x(E1, E2, r.R), r.cc_corner = 1; break;
            case Pattern::B2_BR: r.L = x_at_height(E1, E2, r.T), r.cc_corner = 2; break;
            case Pattern::B2_BL: r.R = x_at_height(E1, E2, r.T), r.cc_corner = 3; break;
            case Pattern::B3_TR:
            case Pattern::B3_TL: {
                const bool tr = Z.pattern == Pattern::B3_TR;  // the free corner is BL (else BR)
                const Frac& side = tr ? r.R : r.L;           // the vertical side through the sc
                Frac cx, cy;
                if (Z.shape == Shape::Mid) {
                    // p on the top line, q on the vertical side: the midpoint of pq.
                    cx = fhalf(fadd(x_at_height(E1, E2, r.T), side));
                    cy = fhalf(fadd(r.T, y_at_x(E1, E2, side)));
                } else {
                    const int w = Z.shape == Shape::EndA ? Z.edge : P_.next(Z.edge);
                    cx = X(w);
                    cy = Y(w);
                }
                r.B = cy;
                (tr ? r.L : r.R) = cx;
                break;
            }
            default: break;
        }
        return r;
    }

    // Feasibility of Gamma(Z) at a rational t in chart q (no breakpoint at t).
    // With `contacts_only`, only the conditions on Gamma(Z) itself (positive sides,
    // contacts in place), not containment in P.
    // FT: Rational, or choi::FieldValue for an algebraic orientation.
    template <class FT = Rational>
    bool feasible_at(const DS& Z, int q, const FT& t, bool contacts_only = false) const {
        const Rect r = rectangle(Z, q);
        const auto L = eval(r.L, t), B = eval(r.B, t), R = eval(r.R, t), T = eval(r.T, t);
        if (!L || !B || !R || !T || !(*L < *R) || !(*B < *T)) return false;
        auto loc = [&](int w) { return choi::local_coordinates(P_.vertex(w), q, t); };
        // Side contacts strictly inside their sides.
        if (Z.top >= 0) { const auto a = loc(Z.top); if (!(*L < a.x && a.x < *R)) return false; }
        if (Z.bottom >= 0) { const auto a = loc(Z.bottom); if (!(*L < a.x && a.x < *R)) return false; }
        if (Z.left >= 0) { const auto a = loc(Z.left); if (!(*B < a.y && a.y < *T)) return false; }
        if (Z.right >= 0) { const auto a = loc(Z.right); if (!(*B < a.y && a.y < *T)) return false; }
        // The cc on the closed edge e (B2; B3 corners are on e or at its endpoints by
        // construction, but the midpoint must be on e).
        if (r.cc_corner >= 0 || Z.shape == Shape::Mid) {
            const int c = r.cc_corner >= 0 ? r.cc_corner : (Z.pattern == Pattern::B3_TR ? 0 : 1);
            const FT cx = (c == 0 || c == 2) ? *L : *R, cy = (c == 0 || c == 1) ? *B : *T;
            const auto a = loc(Z.edge), b = loc(P_.next(Z.edge));
            const FT d1 = (cx - a.x) * (b.x - a.x) + (cy - a.y) * (b.y - a.y);
            const FT d2 = (cx - b.x) * (a.x - b.x) + (cy - b.y) * (a.y - b.y);
            if (d1 < FT(0) || d2 < FT(0)) return false;
        }
        if (contacts_only) return true;
        return box_in_polygon(*L, *B, *R, *T, q, t);
    }

    // The closed box [L,R] x [B,T] (local coordinates of chart q at t) lies in P: no edge
    // of P meets its open interior, and its centre is inside P.
    template <class FT>
    bool box_in_polygon(const FT& L, const FT& B, const FT& R, const FT& T, int q, const FT& t) const {
        std::vector<choi::LocalPoint<FT>> V;
        V.reserve(static_cast<size_t>(n_));
        for (int i = 0; i < n_; ++i) V.push_back(choi::local_coordinates(P_.vertex(i), q, t));
        for (int i = 0; i < n_; ++i)
            if (segment_meets_open_box(V[i], V[P_.next(i)], L, B, R, T)) return false;
        const FT cx = (L + R) / FT(2), cy = (B + T) / FT(2);
        bool inside = false;  // crossing number; the centre is not on the boundary
        for (int i = 0; i < n_; ++i) {
            const auto& a = V[i];
            const auto& b = V[P_.next(i)];
            if ((a.y > cy) != (b.y > cy)) {
                const FT x = a.x + (cy - a.y) * (b.x - a.x) / (b.y - a.y);
                if (x > cx) inside = !inside;
            }
        }
        return inside;
    }
    template <class FT>
    static bool segment_meets_open_box(const choi::LocalPoint<FT>& a, const choi::LocalPoint<FT>& b, const FT& L,
                                       const FT& B, const FT& R, const FT& T) {
        // s in [0, 1] with L < x(s) < R and B < y(s) < T. Each strict constraint is an open
        // interval of s; the result is nonempty unless the bounds cross.
        FT lo(0), hi(1);
        bool lo_open = false, hi_open = false;
        auto clip = [&](const FT& p0, const FT& d, const FT& lim, bool upper) {
            // upper: p0 + s d < lim; else p0 + s d > lim.
            if (d == FT(0)) return upper ? p0 < lim : p0 > lim;
            const FT s = (lim - p0) / d;
            const bool gives_upper = upper == (d > FT(0));  // s < bound
            if (gives_upper) {
                if (s < hi || (s == hi && !hi_open)) hi = s, hi_open = true;
            } else {
                if (s > lo || (s == lo && !lo_open)) lo = s, lo_open = true;
            }
            return true;
        };
        const FT dx = b.x - a.x, dy = b.y - a.y;
        if (!clip(a.x, dx, L, false) || !clip(a.x, dx, R, true) || !clip(a.y, dy, B, false) || !clip(a.y, dy, T, true))
            return false;
        return lo < hi || (lo == hi && !lo_open && !hi_open);
    }

    // Area of Gamma(Z) in chart q as a rational function of t (true area: the local
    // coordinates are scaled by 1/cos, so the area is divided by 1 + t^2).
    Frac area(const DS& Z, int q) const {
        const Rect r = rectangle(Z, q);
        const Frac a = fmul(fsub(r.R, r.L), fsub(r.T, r.B));
        return {a.N, a.D * Poly{Rational(1), Rational(0), Rational(1)}};
    }

    // Polynomials whose roots contain every orientation in chart q at which the
    // feasibility of Gamma(Z) can change.
    // With `contacts_only`, those of the contact conditions alone.
    std::vector<Poly> breakpoints(const DS& Z, int q, bool contacts_only = false) const {
        const Rect r = rectangle(Z, q);
        std::vector<Poly> out;
        auto add = [&](const Frac& f) {
            out.push_back(f.N);
            out.push_back(f.D);
        };
        add(fsub(r.R, r.L));
        add(fsub(r.T, r.B));
        std::vector<choi::LocalLin> V;
        for (int i = 0; i < n_; ++i) V.push_back(choi::local_lin(P_.vertex(i), q));
        std::vector<int> ws;  // vertices whose position against the sides matters
        if (contacts_only) {
            for (int w : {Z.top, Z.left, Z.bottom, Z.right})
                if (w >= 0) ws.push_back(w);
        } else {
            for (int w = 0; w < n_; ++w) ws.push_back(w);
        }
        for (int w : ws)
            for (const Frac* s : {&r.L, &r.R}) add(fsub(choi::frac(V[w].X), *s));
        for (int w : ws)
            for (const Frac* s : {&r.B, &r.T}) add(fsub(choi::frac(V[w].Y), *s));
        const std::array<std::pair<const Frac*, const Frac*>, 4> corners{
            {{&r.L, &r.B}, {&r.R, &r.B}, {&r.L, &r.T}, {&r.R, &r.T}}};
        if (!contacts_only)
            for (int e = 0; e < n_; ++e)
                for (const auto& [cx, cy] : corners) out.push_back(corner_line(*cx, *cy, V[e], V[P_.next(e)]));
        if (Z.edge >= 0) {  // the corner reaching an endpoint of e
            const auto &A = V[Z.edge], &Bv = V[P_.next(Z.edge)];
            for (const auto& [cx, cy] : corners) {
                for (const auto* w : {&A, &Bv}) {
                    add(fsub(*cx, choi::frac(w->X)));
                    add(fsub(*cy, choi::frac(w->Y)));
                }
            }
        }
        return out;
    }

    // Every local maximum of the area of Gamma(Z) over the closure of its feasible set,
    // over the whole turn.
    std::vector<LocalMax> local_maxima(const DS& Z) const {
        // Feasible closed runs in each chart, as [a, b] with b possibly the chart's end.
        struct Run {
            int q;
            RealRoot a, b;
            bool b_inf;
        };
        std::vector<Run> runs;
        std::array<Poly, 4> g;  // numerator of the derivative of the area, per chart
        std::array<Frac, 4> A;
        auto roots_of = [&](const std::vector<Poly>& ps) {
            std::vector<RealRoot> rs{RealRoot(Rational(0))};
            std::set<Poly> seen;
            for (Poly p : ps) {
                p = choi::trim(p);
                if (p.size() < 2) continue;
                const Rational lead = p.back();
                for (auto& c : p) c /= lead;
                if (!seen.insert(p).second) continue;
                for (auto& x : RealRoot::real_roots(p))
                    if (x > RealRoot(Rational(0))) rs.push_back(x);
            }
            std::sort(rs.begin(), rs.end());
            rs.erase(std::unique(rs.begin(), rs.end()), rs.end());
            return rs;
        };
        auto sample = [](const std::vector<RealRoot>& rs, size_t i) {
            return i + 1 == rs.size() ? choi::rational_between(rs[i], RealRoot(Rational(static_cast<long>(rs[i].approx()) + 2)))
                                      : choi::rational_between(rs[i], rs[i + 1]);
        };
        // Per chart: the breakpoints and each gap's feasibility (for the singletons below);
        // a chart skipped by stage 1 has no feasible gap and no gap feasible for the contacts.
        std::array<std::vector<RealRoot>, 4> RS;
        std::array<std::vector<char>, 4> FE;
        for (int q = 0; q < 4; ++q) {
            A[q] = area(Z, q);
            g[q] = choi::trim(choi::derivative(A[q].N) * A[q].D - A[q].N * choi::derivative(A[q].D));
            // Stage 1: the contact conditions alone, from a few polynomials. Feasibility
            // needs them on an open interval, so a chart without one has nothing.
            {
                const auto rs = roots_of(breakpoints(Z, q, true));
                bool any = false;
                for (size_t i = 0; i < rs.size() && !any; ++i) any = feasible_at(Z, q, sample(rs, i), true);
                if (!any) continue;
            }
            const auto rs = roots_of(breakpoints(Z, q));
            RS[q] = rs;
            FE[q].assign(rs.size(), 0);
            for (size_t i = 0; i < rs.size(); ++i) {
                const bool last = i + 1 == rs.size();
                const Rational s = sample(rs, i);
                if (!feasible_at(Z, q, s)) continue;
                FE[q][i] = 1;
                if (!runs.empty() && runs.back().q == q && !runs.back().b_inf && runs.back().b == rs[i])
                    runs.back().b_inf = last, runs.back().b = last ? rs[i] : rs[i + 1];
                else
                    runs.push_back({q, rs[i], last ? rs[i] : rs[i + 1], last});
            }
        }
        // Join runs across the chart boundaries (the end of chart q is t = 0 of q + 1).
        struct Piece {
            int q;
            RealRoot a, b;
            bool b_inf;
        };
        std::vector<std::vector<Piece>> joined;
        for (const auto& r : runs) {
            const bool at_zero = r.a == RealRoot(Rational(0));
            if (!joined.empty() && at_zero && joined.back().back().b_inf && joined.back().back().q == r.q - 1)
                joined.back().push_back({r.q, r.a, r.b, r.b_inf});
            else
                joined.push_back({{r.q, r.a, r.b, r.b_inf}});
        }
        bool full_turn = false;
        if (joined.size() >= 2 && joined.back().back().b_inf && joined.back().back().q == 3 &&
            joined.front().front().q == 0 && joined.front().front().a == RealRoot(Rational(0))) {
            auto& last = joined.back();
            last.insert(last.end(), joined.front().begin(), joined.front().end());
            joined.erase(joined.begin());
        } else if (joined.size() == 1 && joined[0].size() == 4 && joined[0].back().b_inf &&
                   joined[0].front().a == RealRoot(Rational(0))) {
            full_turn = true;
        }
        // Sign of the derivative just before / after t in chart q.
        auto sign_after = [&](int q, const RealRoot& t) { return choi::sign_after(g[q], t); };
        auto sign_before = [&](int q, const RealRoot& t) {
            if (t == RealRoot(Rational(0))) {  // the end of chart q - 1: sign at t -> infinity
                const Poly& h = g[(q + 3) % 4];
                return h.empty() ? 0 : sgn(h.back());
            }
            if (g[q].empty()) return 0;
            RealRoot lo(Rational(0));
            for (const auto& x : RealRoot::real_roots(g[q]))
                if (x < t && x > lo) lo = x;
            return sgn(eval(g[q], choi::rational_between(lo, t)));
        };
        auto value = [&](int q, const RealRoot& t) { return choi::value_at(A[q], t).to_root(); };
        std::vector<LocalMax> out;
        // Singletons (issue #42): a breakpoint with infeasible gaps on both sides, feasible
        // itself. Its strict contact conditions hold near it, and the closed corner condition
        // fails on at most one side, so the contacts hold on a gap next to it: that filters
        // the exact test, which runs in Q(t) at the breakpoint.
        for (int q = 0; q < 4; ++q)
            for (size_t i = 0; i < RS[q].size(); ++i) {
                const int pq = (q + 3) % 4;
                const bool before = i > 0 ? FE[q][i - 1] != 0 : (!FE[pq].empty() && FE[pq].back() != 0);
                if (before || FE[q][i]) continue;
                auto contacts = [&](int cq, size_t k) { return feasible_at(Z, cq, sample(RS[cq], k), true); };
                const bool c_before = i > 0 ? contacts(q, i - 1) : (!RS[pq].empty() && contacts(pq, RS[pq].size() - 1));
                if (!c_before && !contacts(q, i)) continue;
                const RealRoot& t0 = RS[q][i];
                const bool feasible = t0.is_rational() ? feasible_at(Z, q, t0.rational_value())
                                                       : feasible_at(Z, q, choi::FieldValue::generator(t0));
                if (feasible) out.push_back({Z, Angle(q, t0), value(q, t0), true, true});
            }
        for (const auto& run : joined) {
            for (size_t k = 0; k < run.size(); ++k) {
                const Piece& p = run[k];
                const bool first = k == 0 && !full_turn, last = k + 1 == run.size() && !full_turn;
                // Interior critical points of the piece.
                if (!g[p.q].empty())
                    for (const auto& x : RealRoot::real_roots(g[p.q])) {
                        if (!(x > p.a) || (!p.b_inf && !(x < p.b))) continue;
                        if (sign_before(p.q, x) > 0 && sign_after(p.q, x) < 0)
                            out.push_back({Z, Angle(p.q, x), value(p.q, x), false});
                    }
                // The joint with the next chart, inside the run.
                if (p.b_inf && !last) {
                    const int nq = (p.q + 1) % 4;
                    const RealRoot zero(Rational(0));
                    if (sign_before(nq, zero) > 0 && sign_after(nq, zero) < 0)
                        out.push_back({Z, Angle(nq, zero), value(nq, zero), false});
                }
                if (first && sign_after(p.q, p.a) <= 0) out.push_back({Z, Angle(p.q, p.a), value(p.q, p.a), true});
                if (last) {
                    if (p.b_inf) {
                        const int nq = (p.q + 1) % 4;
                        const RealRoot zero(Rational(0));
                        if (sign_before(nq, zero) >= 0) out.push_back({Z, Angle(nq, zero), value(nq, zero), true});
                    } else if (sign_before(p.q, p.b) >= 0) {
                        out.push_back({Z, Angle(p.q, p.b), value(p.q, p.b), true});
                    }
                }
            }
        }
        return out;
    }

    const prs::SimplePolygon& polygon() const { return P_; }

   private:
    const prs::SimplePolygon& P_;
    int n_;
    std::vector<std::vector<char>> vis_, sees_edge_;
};

}  // namespace bref
