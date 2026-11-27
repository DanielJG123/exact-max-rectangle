// Brute-force reference for the rectangle types given by a contact pattern (types B to E,
// journal Section 2.2 and Fig. 1), with a reflex vertex u as the side contact (sc) on the
// top side. Like b_reference.hpp it uses no staircase, event map or queue.
//
// A pattern says which sides carry an sc (a reflex vertex on the side, not at a corner)
// and which corners carry a corner contact (cc: the corner on a polygon edge). In the axes
// C_theta, chart q, t = tan(theta - q pi/2), the unknowns are the sides L, R, B, T, and each
// contact is a linear equation with coefficients polynomial in t:
// - sc vertex w on the top (bottom, left, right) side: T = w_y (B = w_y, L = w_x, R = w_x);
// - cc at a corner (X, Y) on edge E1 E2: dY X - dX Y = E1x dY - E1y dX.
// Four equations fix the rectangle (Cramer's rule, so its sides are quotients of
// polynomial determinants). With three, Gamma_theta(Z) is the largest axis-aligned
// rectangle satisfying Z (Section 2.3): along the one free direction the area is a
// quadratic, maximal at its vertex (the paper's midpoint rule for B3, C1, F1, ...) or,
// if the vertex is not allowed, with a cc at an end vertex of its edge. The reference
// takes the vertex and each "cc at an end vertex" as separate shapes, so the largest area
// is the largest over shapes; a local maximum of one shape need not be an LMR.
//
// Placements: all images of a subtype's pattern under the eight symmetries of the square
// that have an sc on the top side, without repeats. Feasibility and local maxima are
// computed as in b_reference.hpp (roots of every polynomial at which feasibility can
// change; one rational sample per gap; critical points and interval ends, charts joined).
#pragma once

#include "choi/algebraic.hpp"
#include "choi/rotation.hpp"
#include "choi/staircase.hpp"
#include "prs/visibility.hpp"

#include <algorithm>
#include <array>
#include <functional>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <vector>

namespace pref {

using choi::Angle;
using choi::Frac;
using choi::Poly;
using choi::Rational;
using choi::RealRoot;
using choi::operator+;
using choi::operator-;
using choi::operator*;

// Sides T, R, B, L (clockwise) and corners TL, TR, BR, BL (clockwise): corner k is between
// side k (above or below) and side k + 3 ... see corner_sides().
enum Side { T = 0, R = 1, B = 2, L = 3 };
enum Corner { TL = 0, TR = 1, BR = 2, BL = 3 };
inline std::pair<int, int> corner_sides(int c) {  // (vertical side, horizontal side)
    switch (c) {
        case TL: return {L, T};
        case TR: return {R, T};
        case BR: return {R, B};
        default: return {L, B};
    }
}

struct Pattern {
    std::string subtype;      // "C1", ...
    std::array<char, 4> sc{};  // per side
    std::array<char, 4> cc{};  // per corner
    bool operator<(const Pattern& o) const { return std::tie(subtype, sc, cc) < std::tie(o.subtype, o.sc, o.cc); }
    bool operator==(const Pattern& o) const { return subtype == o.subtype && sc == o.sc && cc == o.cc; }
    int constraints() const {
        int k = 0;
        for (int i = 0; i < 4; ++i) k += sc[i] + cc[i];
        return k;
    }
    std::string str() const {
        static const char* sn[] = {"T", "R", "B", "L"};
        static const char* cn[] = {"TL", "TR", "BR", "BL"};
        std::string s = subtype + " [sc";
        for (int i = 0; i < 4; ++i)
            if (sc[i]) s += std::string(" ") + sn[i];
        s += "; cc";
        for (int i = 0; i < 4; ++i)
            if (cc[i]) s += std::string(" ") + cn[i];
        return s + "]";
    }
    // A quarter turn clockwise: T -> R -> B -> L, TL -> TR -> BR -> BL.
    Pattern turned() const {
        Pattern p = *this;
        for (int i = 0; i < 4; ++i) p.sc[(i + 1) % 4] = sc[i], p.cc[(i + 1) % 4] = cc[i];
        return p;
    }
    // The mirror image x -> -x: L <-> R, TL <-> TR, BL <-> BR.
    Pattern mirrored() const {
        Pattern p = *this;
        std::swap(p.sc[L], p.sc[R]);
        std::swap(p.cc[TL], p.cc[TR]);
        std::swap(p.cc[BL], p.cc[BR]);
        return p;
    }
};

// Every placement with an sc on the top side.
inline std::vector<Pattern> placements(const Pattern& base) {
    std::set<Pattern> out;
    Pattern p = base;
    for (int m = 0; m < 2; ++m) {
        for (int r = 0; r < 4; ++r) {
            if (p.sc[T]) out.insert(p);
            p = p.turned();
        }
        p = p.mirrored();
    }
    return {out.begin(), out.end()};
}

// The canonical subtypes (Section 2.2), drawn with the sc of the definition on the top.
inline std::vector<Pattern> canonical_subtypes() {
    auto mk = [](const char* name, std::initializer_list<int> sc, std::initializer_list<int> cc) {
        Pattern p;
        p.subtype = name;
        for (int s : sc) p.sc[s] = 1;
        for (int c : cc) p.cc[c] = 1;
        return p;
    };
    return {
        // B: an sc on each side at a corner c (here TR: sides T, R).
        mk("B1", {T, R, B, L}, {}), mk("B2", {T, R, B}, {BL}), mk("B3", {T, R}, {BL}),
        // C: ccs on opposite corners c, c' and an sc on a side e at c. C2: an sc on the side
        // at c' adjacent to e; C3: an sc on the side opposite to e.
        mk("C1", {T}, {TR, BL}), mk("C2", {T, L}, {TR, BL}), mk("C3", {T, B}, {TR, BL}),
        // D: an sc on a side e and a cc on each end of e. D1: another cc; D2: an sc on the
        // side opposite to e.
        mk("D1", {T}, {TL, TR, BL}), mk("D2", {T, B}, {TL, TR}),
        // E: an sc on a side e and a cc on each end of the opposite side e'. E2: another sc
        // on a side other than e and e'; E3: another cc on an end of e.
        mk("E1", {T}, {BL, BR}), mk("E2", {T, L}, {BL, BR}), mk("E3", {T}, {TL, BL, BR}),
    };
}

// A DS: the pattern, an sc vertex per side, a cc edge per corner, and for three
// constraints the shape: -1 the vertex of the quadratic, else 2 * corner + (0 | 1) for
// that cc at the first or second end of its edge.
struct DS {
    Pattern pattern;
    std::array<int, 4> sc{-1, -1, -1, -1};
    std::array<int, 4> cc{-1, -1, -1, -1};
    int shape = -1;
    bool operator<(const DS& o) const { return std::tie(pattern, sc, cc, shape) < std::tie(o.pattern, o.sc, o.cc, o.shape); }
    bool operator==(const DS& o) const { return !(*this < o) && !(o < *this); }
};

struct LocalMax {
    DS Z;
    Angle th;
    RealRoot area;
    bool endpoint;
};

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
inline Frac fsub(const Frac& a, const Frac& b) {
    if (a.D == b.D) return {a.N - b.N, a.D};
    return {a.N * b.D - b.N * a.D, a.D * b.D};
}
inline Frac fmul(const Frac& a, const Frac& b) { return {a.N * b.N, a.D * b.D}; }

// Determinant of a small matrix of polynomials (Laplace expansion).
inline Poly det(const std::vector<std::vector<Poly>>& M) {
    const size_t n = M.size();
    if (n == 1) return M[0][0];
    Poly out;
    for (size_t j = 0; j < n; ++j) {
        if (choi::trim(M[0][j]).empty()) continue;
        std::vector<std::vector<Poly>> S;
        for (size_t i = 1; i < n; ++i) {
            std::vector<Poly> row;
            for (size_t k = 0; k < n; ++k)
                if (k != j) row.push_back(M[i][k]);
            S.push_back(row);
        }
        const Poly term = M[0][j] * det(S);
        out = (j % 2 == 0) ? out + term : out - term;
    }
    return choi::trim(out);
}

class Reference {
   public:
    explicit Reference(const prs::SimplePolygon& P) : P_(P), n_(P.size()) {
        vis_.assign(static_cast<size_t>(n_), std::vector<char>(static_cast<size_t>(n_), 0));
        sees_edge_ = vis_;
        for (int z = 0; z < n_; ++z) {
            try {
                for (const auto& s : prs::visibility_from_vertex(P, z).chain) {
                    if (s.vertex >= 0) {
                        if (s.vertex != P.next(z) && s.vertex != P.prev(z)) vis_[z][s.vertex] = 1;
                        sees_edge_[z][s.vertex] = sees_edge_[z][P.prev(s.vertex)] = 1;
                    }
                    if (s.edge >= 0) sees_edge_[z][s.edge] = 1;
                }
            } catch (const prs::DegenerateInput&) {
                std::fill(vis_[z].begin(), vis_[z].end(), 1);
                std::fill(sees_edge_[z].begin(), sees_edge_[z].end(), 1);
            }
        }
    }

    // Every DS of a placement with top sc u. The contacts of a rectangle in P see each
    // other through it, and each cc's edge has a part visible from u.
    std::vector<DS> determining_sets(int u, const Pattern& pat) const {
        std::vector<DS> out;
        if (!P_.is_reflex(u) || !pat.sc[T]) return out;
        std::vector<int> Rv, Ev;
        for (int w = 0; w < n_; ++w)
            if (w != u && P_.is_reflex(w) && vis_[u][w]) Rv.push_back(w);
        for (int e = 0; e < n_; ++e)
            if (sees_edge_[u][e]) Ev.push_back(e);
        std::vector<int> sides, corners;
        for (int s = 1; s < 4; ++s)
            if (pat.sc[s]) sides.push_back(s);
        for (int c = 0; c < 4; ++c)
            if (pat.cc[c]) corners.push_back(c);
        DS Z;
        Z.pattern = pat;
        Z.sc[T] = u;
        std::vector<int> used{u};
        std::function<void(size_t)> pick_sc;
        std::function<void(size_t)> pick_cc = [&](size_t i) {
            if (i == corners.size()) {
                if (pat.constraints() == 3) {
                    DS Y = Z;
                    Y.shape = -1;
                    out.push_back(Y);
                    for (int c : corners)
                        for (int k = 0; k < 2; ++k) {
                            Y.shape = 2 * c + k;
                            out.push_back(Y);
                        }
                } else {
                    out.push_back(Z);
                }
                return;
            }
            for (int e : Ev) {
                bool dup = false;
                for (size_t j = 0; j < i; ++j) dup = dup || Z.cc[corners[j]] == e;
                if (dup) continue;
                Z.cc[corners[i]] = e;
                pick_cc(i + 1);
            }
            Z.cc[corners[i]] = -1;
        };
        pick_sc = [&](size_t i) {
            if (i == sides.size()) {
                pick_cc(0);
                return;
            }
            for (int w : Rv) {
                bool ok = true;
                for (int x : used) ok = ok && x != w && vis_[x][w];
                if (!ok) continue;
                Z.sc[sides[i]] = w;
                used.push_back(w);
                pick_sc(i + 1);
                used.pop_back();
            }
            Z.sc[sides[i]] = -1;
        };
        pick_sc(0);
        return out;
    }

    struct Rect {
        Frac S[4];  // sides T, R, B, L
        bool ok = false;
    };
    choi::LocalLin V(int i, int q) const { return choi::local_lin(P_.vertex(i), q); }
    // Gamma(Z) in chart q, or !ok if the contacts do not fix it (singular system).
    Rect rectangle(const DS& Z, int q) const {
        // Unknown order: T, R, B, L. Rows: coefficients (polynomials) and right side.
        std::vector<std::array<Poly, 5>> rows;
        auto var_of = [](int side) { return side; };
        for (int s = 0; s < 4; ++s) {
            if (Z.sc[s] < 0) continue;
            std::array<Poly, 5> r{};
            r[var_of(s)] = {Rational(1)};
            const auto l = V(Z.sc[s], q);
            r[4] = (s == T || s == B) ? l.Y : l.X;
            rows.push_back(r);
        }
        for (int c = 0; c < 4; ++c) {
            if (Z.cc[c] < 0) continue;
            const auto [vs, hs] = corner_sides(c);
            if (Z.shape >= 0 && Z.shape / 2 == c) {  // the corner at an end vertex of its edge
                const int w = Z.shape % 2 == 0 ? Z.cc[c] : P_.next(Z.cc[c]);
                const auto l = V(w, q);
                std::array<Poly, 5> a{}, b{};
                a[vs] = {Rational(1)}, a[4] = l.X;
                b[hs] = {Rational(1)}, b[4] = l.Y;
                rows.push_back(a);
                rows.push_back(b);
                continue;
            }
            const auto E1 = V(Z.cc[c], q), E2 = V(P_.next(Z.cc[c]), q);
            const Poly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
            std::array<Poly, 5> r{};
            r[vs] = dY;
            r[hs] = Poly{} - dX;
            r[4] = E1.X * dY - E1.Y * dX;
            rows.push_back(r);
        }
        Rect out;
        auto column = [&](const std::vector<int>& cols, int replace, const std::vector<Poly>& with) {
            std::vector<std::vector<Poly>> M;
            for (size_t i = 0; i < cols.size(); ++i) {
                std::vector<Poly> row;
                for (size_t j = 0; j < cols.size(); ++j)
                    row.push_back(static_cast<int>(j) == replace ? with[i] : rows[i][cols[j]]);
                M.push_back(row);
            }
            return det(M);
        };
        if (rows.size() == 4) {
            const std::vector<int> cols{0, 1, 2, 3};
            std::vector<Poly> rhs;
            for (auto& r : rows) rhs.push_back(r[4]);
            const Poly D = column(cols, -1, rhs);
            if (D.empty()) return out;
            for (int j = 0; j < 4; ++j) out.S[j] = {column(cols, j, rhs), D};
            out.ok = true;
            return out;
        }
        if (rows.size() != 3) return out;
        // One free unknown f = z: the others are (N + z M) / D; maximize the quadratic area.
        for (int f = 0; f < 4; ++f) {
            std::vector<int> cols;
            for (int j = 0; j < 4; ++j)
                if (j != f) cols.push_back(j);
            std::vector<Poly> rhs, neg;
            for (auto& r : rows) rhs.push_back(r[4]), neg.push_back(Poly{} - r[f]);
            const Poly D = column(cols, -1, rhs);
            if (D.empty()) continue;
            std::array<Poly, 4> N, M;  // side = (N + z M) / D
            for (size_t j = 0; j < 3; ++j) {
                N[cols[j]] = column(cols, static_cast<int>(j), rhs);
                M[cols[j]] = column(cols, static_cast<int>(j), neg);
            }
            N[f] = {};
            M[f] = D;  // z = (0 + z D) / D
            // Width (R - L) = (p0 + z p1) / D, height (T - B) = (q0 + z q1) / D.
            const Poly p0 = N[R] - N[L], p1 = M[R] - M[L], q0 = N[T] - N[B], q1 = M[T] - M[B];
            const Poly a = choi::trim(p1 * q1);
            if (a.empty()) return out;  // the area is linear in z: no largest rectangle
            // z* = -(p0 q1 + p1 q0) / (2 p1 q1).
            const Poly zn = Poly{} - (p0 * q1 + p1 * q0), zd = Poly{Rational(2)} * a;
            for (int j = 0; j < 4; ++j) out.S[j] = {N[j] * zd + M[j] * zn, D * zd};
            out.ok = true;
            return out;
        }
        return out;
    }

    // Area of Gamma(Z) in chart q (true area: divided by 1 + t^2).
    Frac area(const Rect& r) const {
        const Frac a = fmul(fsub(r.S[R], r.S[L]), fsub(r.S[T], r.S[B]));
        return {a.N, a.D * Poly{Rational(1), Rational(0), Rational(1)}};
    }

    // Feasibility at a rational t (no breakpoint there). contacts_only: not containment.
    bool feasible_at(const DS& Z, const Rect& r, int q, const Rational& t, bool contacts_only = false) const {
        if (!r.ok) return false;
        std::optional<Rational> s[4];
        for (int j = 0; j < 4; ++j)
            if (!(s[j] = eval(r.S[j], t))) return false;
        const Rational &Tv = *s[T], &Rv = *s[R], &Bv = *s[B], &Lv = *s[L];
        if (!(Lv < Rv) || !(Bv < Tv)) return false;
        auto loc = [&](int w) { return choi::local_coordinates(P_.vertex(w), q, t); };
        for (int side = 0; side < 4; ++side) {
            if (Z.sc[side] < 0) continue;
            const auto a = loc(Z.sc[side]);
            if (side == T || side == B) {
                if (!(Lv < a.x && a.x < Rv)) return false;
            } else if (!(Bv < a.y && a.y < Tv)) {
                return false;
            }
        }
        for (int c = 0; c < 4; ++c) {
            if (Z.cc[c] < 0 || (Z.shape >= 0 && Z.shape / 2 == c)) continue;
            const auto [vs, hs] = corner_sides(c);
            const Rational cx = *s[vs], cy = *s[hs];
            const auto a = loc(Z.cc[c]), b = loc(P_.next(Z.cc[c]));
            if ((cx - a.x) * (b.x - a.x) + (cy - a.y) * (b.y - a.y) < 0) return false;
            if ((cx - b.x) * (a.x - b.x) + (cy - b.y) * (a.y - b.y) < 0) return false;
        }
        if (contacts_only) return true;
        return box_in_polygon(Lv, Bv, Rv, Tv, q, t);
    }
    bool box_in_polygon(const Rational& L0, const Rational& B0, const Rational& R0, const Rational& T0, int q,
                        const Rational& t) const {
        std::vector<choi::LocalPoint<Rational>> W;
        for (int i = 0; i < n_; ++i) W.push_back(choi::local_coordinates(P_.vertex(i), q, t));
        for (int i = 0; i < n_; ++i)
            if (segment_meets_open_box(W[i], W[P_.next(i)], L0, B0, R0, T0)) return false;
        const Rational cx = (L0 + R0) / 2, cy = (B0 + T0) / 2;
        bool inside = false;
        for (int i = 0; i < n_; ++i) {
            const auto& a = W[i];
            const auto& b = W[P_.next(i)];
            if ((a.y > cy) != (b.y > cy) && a.x + (cy - a.y) * (b.x - a.x) / (b.y - a.y) > cx) inside = !inside;
        }
        return inside;
    }
    static bool segment_meets_open_box(const choi::LocalPoint<Rational>& a, const choi::LocalPoint<Rational>& b,
                                       const Rational& L0, const Rational& B0, const Rational& R0, const Rational& T0) {
        Rational lo = 0, hi = 1;
        bool lo_open = false, hi_open = false;
        auto clip = [&](const Rational& p0, const Rational& d, const Rational& lim, bool upper) {
            if (d == 0) return upper ? p0 < lim : p0 > lim;
            const Rational s = (lim - p0) / d;
            if (upper == (d > 0)) {
                if (s < hi || (s == hi && !hi_open)) hi = s, hi_open = true;
            } else if (s > lo || (s == lo && !lo_open)) {
                lo = s, lo_open = true;
            }
            return true;
        };
        const Rational dx = b.x - a.x, dy = b.y - a.y;
        if (!clip(a.x, dx, L0, false) || !clip(a.x, dx, R0, true) || !clip(a.y, dy, B0, false) ||
            !clip(a.y, dy, T0, true))
            return false;
        return lo < hi || (lo == hi && !lo_open && !hi_open);
    }

    // Polynomials whose roots contain every orientation in chart q at which feasibility can
    // change (contacts_only: those of the contact conditions alone).
    std::vector<Poly> breakpoints(const DS& Z, const Rect& r, int q, bool contacts_only) const {
        std::vector<Poly> out;
        auto add = [&](const Frac& f) {
            out.push_back(f.N);
            out.push_back(f.D);
        };
        add(fsub(r.S[R], r.S[L]));
        add(fsub(r.S[T], r.S[B]));
        std::vector<int> ws;
        if (contacts_only) {
            for (int w : Z.sc)
                if (w >= 0) ws.push_back(w);
        } else {
            for (int w = 0; w < n_; ++w) ws.push_back(w);
        }
        for (int w : ws) {
            const auto l = V(w, q);
            for (int s : {L, R}) add(fsub(choi::frac(l.X), r.S[s]));
            for (int s : {B, T}) add(fsub(choi::frac(l.Y), r.S[s]));
        }
        for (int c = 0; c < 4; ++c) {
            const auto [vs, hs] = corner_sides(c);
            if (!contacts_only)
                for (int e = 0; e < n_; ++e) out.push_back(choi::corner_on_line(r.S[vs], r.S[hs], V(e, q), V(P_.next(e), q)));
            if (Z.cc[c] >= 0)
                for (int w : {Z.cc[c], P_.next(Z.cc[c])}) {
                    const auto l = V(w, q);
                    add(fsub(r.S[vs], choi::frac(l.X)));
                    add(fsub(r.S[hs], choi::frac(l.Y)));
                }
        }
        return out;
    }

    std::vector<LocalMax> local_maxima(const DS& Z) const {
        struct Run {
            int q;
            RealRoot a, b;
            bool b_inf;
        };
        std::vector<Run> runs;
        std::array<Poly, 4> g;
        std::array<Frac, 4> A;
        std::array<Rect, 4> rc;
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
        for (int q = 0; q < 4; ++q) {
            rc[q] = rectangle(Z, q);
            if (!rc[q].ok) continue;
            A[q] = area(rc[q]);
            g[q] = choi::trim(choi::derivative(A[q].N) * A[q].D - A[q].N * choi::derivative(A[q].D));
            {
                const auto rs = roots_of(breakpoints(Z, rc[q], q, true));
                bool any = false;
                for (size_t i = 0; i < rs.size() && !any; ++i) any = feasible_at(Z, rc[q], q, sample(rs, i), true);
                if (!any) continue;
            }
            const auto rs = roots_of(breakpoints(Z, rc[q], q, false));
            for (size_t i = 0; i < rs.size(); ++i) {
                const bool last = i + 1 == rs.size();
                if (!feasible_at(Z, rc[q], q, sample(rs, i))) continue;
                if (!runs.empty() && runs.back().q == q && !runs.back().b_inf && runs.back().b == rs[i])
                    runs.back().b_inf = last, runs.back().b = last ? rs[i] : rs[i + 1];
                else
                    runs.push_back({q, rs[i], last ? rs[i] : rs[i + 1], last});
            }
        }
        // Join across chart boundaries (the end of chart q is t = 0 of chart q + 1).
        std::vector<std::vector<Run>> joined;
        for (const auto& r : runs) {
            const bool at_zero = r.a == RealRoot(Rational(0));
            if (!joined.empty() && at_zero && joined.back().back().b_inf && joined.back().back().q == r.q - 1)
                joined.back().push_back(r);
            else
                joined.push_back({r});
        }
        bool full_turn = false;
        if (joined.size() >= 2 && joined.back().back().b_inf && joined.back().back().q == 3 && joined.front().front().q == 0 &&
            joined.front().front().a == RealRoot(Rational(0))) {
            auto& last = joined.back();
            last.insert(last.end(), joined.front().begin(), joined.front().end());
            joined.erase(joined.begin());
        } else if (joined.size() == 1 && joined[0].size() == 4 && joined[0].back().b_inf &&
                   joined[0].front().a == RealRoot(Rational(0))) {
            full_turn = true;
        }
        auto sign_after = [&](int q, const RealRoot& t) { return choi::sign_after(g[q], t); };
        auto sign_before = [&](int q, const RealRoot& t) {
            if (t == RealRoot(Rational(0))) {
                const Poly& h = g[(q + 3) % 4];
                return h.empty() ? 0 : sgn(h.back());
            }
            if (g[q].empty()) return 0;
            RealRoot lo(Rational(0));
            for (const auto& x : RealRoot::real_roots(g[q]))
                if (x < t && x > lo) lo = x;
            return sgn(eval(g[q], choi::rational_between(lo, t)));
        };
        auto value = [&](int q, const RealRoot& t) -> std::optional<RealRoot> {
            if (choi::sign_at(A[q].D, t) == 0) return std::nullopt;
            RealRoot v = choi::value_at(A[q], t).to_root();
            if (!(v > RealRoot(Rational(0)))) return std::nullopt;  // no rectangle (a degenerate side)
            return v;
        };
        std::vector<LocalMax> out;
        auto push = [&](int q, const RealRoot& t, bool endpoint) {
            if (auto v = value(q, t)) out.push_back({Z, Angle(q, t), *v, endpoint});
        };
        for (const auto& run : joined)
            for (size_t k = 0; k < run.size(); ++k) {
                const Run& p = run[k];
                const bool first = k == 0 && !full_turn, last = k + 1 == run.size() && !full_turn;
                if (!g[p.q].empty())
                    for (const auto& x : RealRoot::real_roots(g[p.q])) {
                        if (!(x > p.a) || (!p.b_inf && !(x < p.b))) continue;
                        if (sign_before(p.q, x) > 0 && sign_after(p.q, x) < 0) push(p.q, x, false);
                    }
                const int nq = (p.q + 1) % 4;
                const RealRoot zero(Rational(0));
                if (p.b_inf && !last && sign_before(nq, zero) > 0 && sign_after(nq, zero) < 0) push(nq, zero, false);
                if (first && sign_after(p.q, p.a) <= 0) push(p.q, p.a, true);
                if (last) {
                    if (p.b_inf) {
                        if (sign_before(nq, zero) >= 0) push(nq, zero, true);
                    } else if (sign_before(p.q, p.b) >= 0) {
                        push(p.q, p.b, true);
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

}  // namespace pref
