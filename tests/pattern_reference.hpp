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
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <functional>
#include <map>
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
    bool singleton = false;  // feasible at th alone (issue #42)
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
inline Frac fsub(const Frac& a, const Frac& b) {
    if (a.D == b.D) return {a.N - b.N, a.D};
    return {a.N * b.D - b.N * a.D, a.D * b.D};
}
inline Frac fmul(const Frac& a, const Frac& b) { return {a.N * b.N, a.D * b.D}; }
// N / D in lowest terms (polynomial gcd cancelled). Cramer's quotients often share factors,
// and an orientation where both vanish is a removable 0/0, not a degenerate rectangle:
// left unreduced, the area has no value there and an interval end that is the maximum is
// lost (polygon 0, u 6, E1, chart 3, t ~ 0.3732; the same issue as spec/06 F10 and the
// families' `reduced`, spec/03 3.14).
// Planted bugs, to check that the tests catch them (CHOI_PREF_PLANT=k, spec/07 7.3):
// 1 no corner-on-edge breakpoints; 2 a wrong local condition at TL (dx >= 0); 3 no gcd
// reduction; 4 full-stage vertex breakpoints only for Z's own vertices.
inline int planted() {
    static const int k = std::getenv("CHOI_PREF_PLANT") ? std::atoi(std::getenv("CHOI_PREF_PLANT")) : 0;
    return k;
}
inline Frac reduce(const Frac& f) {
    if (planted() == 3) return f;
    auto to = [](fmpq_poly_t out, const Poly& p) {
        fmpq_poly_zero(out);
        fmpq_t c;
        fmpq_init(c);
        for (size_t i = 0; i < p.size(); ++i) {
            choi::detail::to_fmpq(c, p[i]);
            fmpq_poly_set_coeff_fmpq(out, static_cast<slong>(i), c);
        }
        fmpq_clear(c);
    };
    auto from = [](const fmpq_poly_t in) {
        Poly p;
        fmpq_t c;
        fmpq_init(c);
        for (slong i = 0; i < fmpq_poly_length(in); ++i) {
            fmpq_poly_get_coeff_fmpq(c, in, i);
            p.push_back(choi::detail::from_fmpq(c));
        }
        fmpq_clear(c);
        return choi::trim(p);
    };
    if (choi::trim(f.N).empty() || choi::trim(f.D).empty()) return {choi::trim(f.N), choi::trim(f.D)};
    fmpq_poly_t N, D, G, Q;
    fmpq_poly_init(N), fmpq_poly_init(D), fmpq_poly_init(G), fmpq_poly_init(Q);
    to(N, f.N);
    to(D, f.D);
    fmpq_poly_gcd(G, N, D);
    Frac out = f;
    if (fmpq_poly_degree(G) > 0) {
        fmpq_poly_div(Q, N, G);
        out.N = from(Q);
        fmpq_poly_div(Q, D, G);
        out.D = from(Q);
    }
    fmpq_poly_clear(N), fmpq_poly_clear(D), fmpq_poly_clear(G), fmpq_poly_clear(Q);
    return out;
}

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

// Work counters (profiling).
struct Stats {
    long ds = 0;                  // determining sets enumerated
    long charts = 0;              // (DS, chart) with a solvable rectangle
    long pair_rejected = 0;       // (DS, chart) ruled out by the pair conditions (before the rectangle)
    long pair_isolated = 0;       // distinct pair polynomials isolated (cached across DSs)
    long part_rejected = 0;       // ... rejected by one contact condition on its own
    long contact_charts = 0;      // ... with a feasible sample of the contact conditions alone
    long contact_polys = 0, full_polys = 0;    // polynomials passed to root isolation
    long contact_isolated = 0, full_isolated = 0;  // distinct ones actually isolated
    long samples = 0;             // full feasibility tests at rational samples
    long runs = 0;                // feasible intervals
    double pairs_s = 0, enumerate_s = 0, rectangle_s = 0, contact_s = 0, roots_s = 0, sample_s = 0, maxima_s = 0;
};

// The corner (X, Y) on the line through E1, E2, as a polynomial whose sign is that of the
// cross product (E2 - E1) x (C - E1), times X.D Y.D. The reference's own copy, so that it does
// not share production's predicate (issue #44).
inline Poly corner_line(const Frac& X, const Frac& Y, const choi::LocalLin& E1, const choi::LocalLin& E2) {
    const Poly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
    return dX * (Y.N - E1.Y * Y.D) * X.D - dY * (X.N - E1.X * X.D) * Y.D;
}

class Reference {
   public:
    // prune = false: no visibility pruning (every vertex and edge is a candidate contact), so
    // the enumeration does not depend on prs::visibility_from_vertex (issue #44; slower).
    explicit Reference(const prs::SimplePolygon& P, bool prune = true) : P_(P), n_(P.size()) {
        vis_.assign(static_cast<size_t>(n_), std::vector<char>(static_cast<size_t>(n_), prune ? 0 : 1));
        sees_edge_ = vis_;
        for (int z = 0; z < n_ && prune; ++z) {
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

    // Every DS of a placement with top sc u. Pruned by visibility: the sc vertices are
    // pairwise visible, and every cc's edge has a part visible from every sc vertex.
    // Sound: if Z is feasible on an open interval of orientations, then at all but finitely
    // many of them no vertex of P other than Z's sc vertices lies on the rectangle's
    // boundary (each such incidence is a root of a nonzero polynomial). At such an
    // orientation, for an sc w and a contact point p (an sc vertex or a corner on its
    // edge), the segment wp lies in the closed rectangle, and its relative interior meets
    // no vertex and no edge of P (an edge meeting it would cross into the rectangle, or
    // lie on a side's line with w, three collinear vertices). So p is visible from w:
    // vis_[w][p] for a vertex, a point of V(w)'s boundary chain on p's edge for a corner.
    // Only local maxima of such intervals are reported, so no reported maximum is lost.
    std::vector<DS> determining_sets(int u, const Pattern& pat) const {
        const auto t0 = std::chrono::steady_clock::now();
        struct Done {
            const std::chrono::steady_clock::time_point& t0;
            double& acc;
            ~Done() { acc += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }
        } done{t0, stats_.enumerate_s};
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
                for (int w : Z.sc)
                    if (w >= 0 && !sees_edge_[w][e]) dup = true;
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
        stats_.ds += static_cast<long>(out.size());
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
            for (int j = 0; j < 4; ++j) out.S[j] = reduce({column(cols, j, rhs), D});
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
            for (int j = 0; j < 4; ++j) out.S[j] = reduce({N[j] * zd + M[j] * zn, D * zd});
            out.ok = true;
            return out;
        }
        return out;
    }

    // Area of Gamma(Z) in chart q (true area: divided by 1 + t^2).
    Frac area(const Rect& r) const {
        const Frac a = fmul(fsub(r.S[R], r.S[L]), fsub(r.S[T], r.S[B]));
        return reduce({a.N, a.D * Poly{Rational(1), Rational(0), Rational(1)}});
    }

    // Feasibility at t: a rational (between breakpoints), or a choi::FieldValue (exactly at
    // an algebraic breakpoint, for the singletons of issue #42). contacts_only: not
    // containment.
    template <class FT = Rational>
    bool feasible_at(const DS& Z, const Rect& r, int q, const FT& t, bool contacts_only = false) const {
        if (!r.ok) return false;
        std::optional<FT> s[4];
        for (int j = 0; j < 4; ++j)
            if (!(s[j] = eval(r.S[j], t))) return false;
        const FT &Tv = *s[T], &Rv = *s[R], &Bv = *s[B], &Lv = *s[L];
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
            const FT cx = *s[vs], cy = *s[hs];
            const auto a = loc(Z.cc[c]), b = loc(P_.next(Z.cc[c]));
            if (FT((cx - a.x) * (b.x - a.x) + (cy - a.y) * (b.y - a.y)) < FT(0)) return false;
            if (FT((cx - b.x) * (a.x - b.x) + (cy - b.y) * (a.y - b.y)) < FT(0)) return false;
        }
        if (contacts_only) return true;
        return box_in_polygon(Lv, Bv, Rv, Tv, q, t);
    }
    template <class FT>
    bool box_in_polygon(const FT& L0, const FT& B0, const FT& R0, const FT& T0, int q, const FT& t) const {
        std::vector<choi::LocalPoint<FT>> W;
        for (int i = 0; i < n_; ++i) W.push_back(choi::local_coordinates(P_.vertex(i), q, t));
        for (int i = 0; i < n_; ++i)
            if (segment_meets_open_box(W[i], W[P_.next(i)], L0, B0, R0, T0)) return false;
        const FT cx = (L0 + R0) / FT(2), cy = (B0 + T0) / FT(2);
        bool inside = false;
        for (int i = 0; i < n_; ++i) {
            const auto& a = W[i];
            const auto& b = W[P_.next(i)];
            if ((a.y > cy) != (b.y > cy) && FT(a.x + (cy - a.y) * (b.x - a.x) / (b.y - a.y)) > cx) inside = !inside;
        }
        return inside;
    }
    template <class FT>
    static bool segment_meets_open_box(const choi::LocalPoint<FT>& a, const choi::LocalPoint<FT>& b, const FT& L0,
                                       const FT& B0, const FT& R0, const FT& T0) {
        FT lo(0), hi(1);
        bool lo_open = false, hi_open = false;
        auto clip = [&](const FT& p0, const FT& d, const FT& lim, bool upper) {
            if (d == FT(0)) return upper ? p0 < lim : p0 > lim;
            const FT s = (lim - p0) / d;
            if (upper == (d > FT(0))) {
                if (s < hi || (s == hi && !hi_open)) hi = s, hi_open = true;
            } else if (s > lo || (s == lo && !lo_open)) {
                lo = s, lo_open = true;
            }
            return true;
        };
        const FT dx = b.x - a.x, dy = b.y - a.y;
        if (!clip(a.x, dx, L0, false) || !clip(a.x, dx, R0, true) || !clip(a.y, dy, B0, false) ||
            !clip(a.y, dy, T0, true))
            return false;
        return lo < hi || (lo == hi && !lo_open && !hi_open);
    }

    // Necessary conditions from u and one or two other contacts, independent of the rest of
    // Z, so their polynomials (degree <= 2) are shared by many DSs and isolated once:
    // - an sc w on side L, R or B is below u (w_y < T = u_y), and on L left of u, on R right
    //   of u (u is strictly inside the top side, w on the vertical side's line);
    // - scs on two of L, R, B: L left of R; B right of L and below L's vertex, left of R and
    //   below R's vertex (each sc strictly inside its side);
    // - a cc at TL or TR (not a shape's end vertex): the line y = u_y meets the closed edge,
    //   left of u for TL, right of u for TR;
    // - a cc at BL or BR (not a shape's end vertex): the corner is below u (B < T = u_y) and
    //   left of u for BL (L < u_x), right for BR, so its closed edge has an end below u and
    //   an end on that side of u;
    // - local conditions at each contact: at an sc w strictly inside side s, neither edge at
    //   w points into the open half-plane of the rectangle's side of s (both neighbours of a
    //   top contact have y >= w_y, and so on); at a cc in the relative interior of edge e,
    //   P is locally the half-plane left of e (counterclockwise), so the two directions into
    //   the rectangle from that corner are on its closed left side: TL needs e's dx <= 0 and
    //   dy <= 0, TR dx <= 0 and dy >= 0, BR dx >= 0 and dy >= 0, BL dx >= 0 and dy <= 0.
    // Each is decided by the signs of its own polynomials, so it is constant between their
    // roots; if Z is feasible on an interval, all hold on a whole gap of their union. A
    // chart with no gap where all hold is ruled out without solving for the rectangle.
    //
    // Implementation: per (u, chart) one table. Its gaps are those of the union of the
    // positive roots of every coordinate difference of two vertices and of every edge's
    // crossing polynomial with u's line, a refinement of every condition's own gaps. Each
    // condition is a bitset over these gaps (computed once, by exact evaluation at the gap's
    // rational sample), and a DS needs a gap where the AND of its conditions is set.
    bool pairs_possible(const DS& Z, int q) const {
        const int u = Z.sc[T];
        const PairTable& tab = pair_table(u, q);
        const size_t words = (tab.samples.size() + 63) / 64;
        std::vector<uint64_t> acc(words, ~uint64_t(0));
        bool any_condition = false;
        auto apply = [&](int kind, int a, int b) {
            any_condition = true;
            const std::vector<uint64_t>& bits = pair_bits(tab, u, kind, a, b);
            for (size_t i = 0; i < words; ++i) acc[i] &= bits[i];
        };
        for (int sd : {R, B, L})
            if (Z.sc[sd] >= 0) apply(0, sd, Z.sc[sd]);
        const int wl = Z.sc[L], wr = Z.sc[R], wb = Z.sc[B];
        if (wl >= 0 && wr >= 0) apply(1, wl, wr);
        if (wl >= 0 && wb >= 0) apply(2, wl, 2 * wb + 1);  // b: 2 * bottom vertex + (1: side vertex on L)
        if (wr >= 0 && wb >= 0) apply(2, wr, 2 * wb);
        for (int c : {TL, TR, BL, BR}) {
            const int e = Z.cc[c];
            if (e < 0 || (Z.shape >= 0 && Z.shape / 2 == c)) continue;
            apply(3, c, e);
            apply(5, c, e);
        }
        for (int sd : {T, R, B, L})
            if (Z.sc[sd] >= 0) apply(4, sd, Z.sc[sd]);
        if (!any_condition) return true;
        for (size_t i = 0; i < words; ++i)
            if (acc[i]) return true;
        return false;
    }
    struct PairTable {
        std::vector<Rational> samples;                              // one per gap
        std::vector<std::vector<choi::LocalPoint<Rational>>> at;    // local coordinates per sample
        std::map<std::tuple<int, int, int>, std::vector<uint64_t>> bits;
    };
    const PairTable& pair_table(int u, int q) const {
        auto it = pair_tables_.find({u, q});
        if (it != pair_tables_.end()) return it->second;
        PairTable tab;
        std::vector<RealRoot> rs{RealRoot(Rational(0))};
        auto add = [&](const Poly& p) {
            const auto& r = cached_roots(p);
            rs.insert(rs.end(), r.begin(), r.end());
        };
        const choi::LocalLin U = V(u, q);
        for (int a = 0; a < n_; ++a) {
            const choi::LocalLin A = V(a, q);
            for (int b = a + 1; b < n_; ++b) {
                const choi::LocalLin Bv = V(b, q);
                add(choi::trim(A.X - Bv.X));
                add(choi::trim(A.Y - Bv.Y));
            }
            const choi::LocalLin Bv = V(P_.next(a), q);
            const Poly dy = choi::trim(Bv.Y - A.Y);
            add(choi::trim((A.X - U.X) * dy + (U.Y - A.Y) * (Bv.X - A.X)));
        }
        std::sort(rs.begin(), rs.end());
        rs.erase(std::unique(rs.begin(), rs.end()), rs.end());
        for (size_t i = 0; i < rs.size(); ++i) {
            const Rational t = i + 1 == rs.size() ? choi::rational_between(rs[i], RealRoot(Rational(static_cast<long>(rs[i].approx()) + 2)))
                                                  : choi::rational_between(rs[i], rs[i + 1]);
            tab.samples.push_back(t);
            std::vector<choi::LocalPoint<Rational>> pts;
            for (int w = 0; w < n_; ++w) pts.push_back(choi::local_coordinates(P_.vertex(w), q, t));
            tab.at.push_back(std::move(pts));
        }
        return pair_tables_.emplace(std::make_pair(u, q), std::move(tab)).first->second;
    }
    // kind 0: sc b on side a; 1: scs a on L and b on R; 2: sc a on L or R and sc b / 2 on B
    // (b odd: a on L); 3: cc at corner a on edge b (position); 4: sc b on side a (its edges);
    // 5: cc at corner a inside edge b (the edge's direction).
    const std::vector<uint64_t>& pair_bits(const PairTable& tab_c, int u, int kind, int a, int b) const {
        PairTable& tab = const_cast<PairTable&>(tab_c);
        const auto key = std::make_tuple(kind, a, b);
        auto it = tab.bits.find(key);
        if (it != tab.bits.end()) return it->second;
        std::vector<uint64_t> bits((tab.samples.size() + 63) / 64, 0);
        for (size_t k = 0; k < tab.samples.size(); ++k) {
            const auto& C = tab.at[k];
            const auto& Uc = C[static_cast<size_t>(u)];
            bool ok = false;
            if (kind == 0) {
                const auto& W = C[static_cast<size_t>(b)];
                ok = W.y < Uc.y && (a == L ? W.x < Uc.x : a == R ? W.x > Uc.x : true);
            } else if (kind == 1) {
                ok = C[static_cast<size_t>(b)].x > C[static_cast<size_t>(a)].x;
            } else if (kind == 2) {
                const auto& S = C[static_cast<size_t>(a)];
                const auto& Bw = C[static_cast<size_t>(b / 2)];
                ok = Bw.y < S.y && ((b % 2 == 1) ? Bw.x > S.x : Bw.x < S.x);
            } else if (kind == 4) {  // sc b on side a: its neighbours on the outer side
                const auto& W = C[static_cast<size_t>(b)];
                ok = true;
                for (int nb : {P_.next(b), P_.prev(b)}) {
                    const auto& Nb = C[static_cast<size_t>(nb)];
                    ok = ok && (a == T ? Nb.y >= W.y : a == B ? Nb.y <= W.y : a == L ? Nb.x <= W.x : Nb.x >= W.x);
                }
            } else if (kind == 5) {  // cc at corner a inside edge b: the rectangle on e's left
                const auto& A = C[static_cast<size_t>(b)];
                const auto& Bv = C[static_cast<size_t>(P_.next(b))];
                const Rational dx = Bv.x - A.x, dy = Bv.y - A.y;
                ok = a == TL ? ((planted() == 2 ? dx >= 0 : dx <= 0) && dy <= 0) : a == TR ? (dx <= 0 && dy >= 0) : a == BR ? (dx >= 0 && dy >= 0) : (dx >= 0 && dy <= 0);
            } else {
                const auto& A = C[static_cast<size_t>(b)];
                const auto& Bv = C[static_cast<size_t>(P_.next(b))];
                if (a == TL || a == TR) {
                    const Rational ya = A.y - Uc.y, yb = Bv.y - Uc.y, dy = Bv.y - A.y;
                    if (sgn(ya) * sgn(yb) <= 0 && sgn(dy) != 0) {
                        const Rational cr = (A.x - Uc.x) * dy + (Uc.y - A.y) * (Bv.x - A.x);
                        ok = a == TL ? sgn(cr) * sgn(dy) < 0 : sgn(cr) * sgn(dy) > 0;
                    }
                } else {
                    const bool below = A.y < Uc.y || Bv.y < Uc.y;
                    ok = below && (a == BL ? (A.x < Uc.x || Bv.x < Uc.x) : (A.x > Uc.x || Bv.x > Uc.x));
                }
            }
            if (ok) bits[k / 64] |= uint64_t(1) << (k % 64);
        }
        return tab.bits.emplace(key, std::move(bits)).first->second;
    }
    // Positive real roots of p (cached; p normalized to be monic).
    const std::vector<RealRoot>& cached_roots(Poly p) const {
        static const std::vector<RealRoot> none;
        p = choi::trim(p);
        if (p.size() < 2) return none;
        const Rational lead = p.back();
        for (auto& c : p) c /= lead;
        auto it = pair_cache_.find(p);
        if (it == pair_cache_.end()) {
            ++stats_.pair_isolated;
            std::vector<RealRoot> pos;
            for (auto& x : RealRoot::real_roots(p))
                if (x > RealRoot(Rational(0))) pos.push_back(x);
            it = pair_cache_.emplace(p, std::move(pos)).first;
        }
        return it->second;
    }

    // The contact conditions in parts, each decided by the signs of its own polynomials
    // and of the sides' denominators, so constant between their consecutive roots:
    // part 0, positive width and height; 1 + c, the cc at corner c on its closed edge;
    // 5 + s, the sc on side s strictly inside that side. If Z is feasible on an interval,
    // every part holds on a whole gap of its own roots, so a part with no feasible sample
    // rules the chart out (local_maxima tries them before the joint contact stage).
    std::vector<int> parts(const DS& Z) const {
        std::vector<int> out;
        for (int c = 0; c < 4; ++c)
            if (Z.cc[c] >= 0 && !(Z.shape >= 0 && Z.shape / 2 == c)) out.push_back(1 + c);
        out.push_back(0);
        for (int sd = 0; sd < 4; ++sd)
            if (Z.sc[sd] >= 0) out.push_back(5 + sd);
        return out;
    }
    std::vector<Poly> part_polys(const DS& Z, const Rect& r, int q, int part) const {
        std::vector<Poly> out;
        for (int j = 0; j < 4; ++j) out.push_back(r.S[j].D);
        auto add = [&](const Frac& f) {
            out.push_back(f.N);
            out.push_back(f.D);
        };
        if (part == 0) {
            add(fsub(r.S[R], r.S[L]));
            add(fsub(r.S[T], r.S[B]));
        } else if (part <= 4) {
            const int c = part - 1;
            const auto [vs, hs] = corner_sides(c);
            for (int w : {Z.cc[c], P_.next(Z.cc[c])}) {
                const auto l = V(w, q);
                add(fsub(r.S[vs], choi::frac(l.X)));
                add(fsub(r.S[hs], choi::frac(l.Y)));
            }
        } else {
            const int sd = part - 5;
            const auto l = V(Z.sc[sd], q);
            if (sd == T || sd == B) {
                add(fsub(choi::frac(l.X), r.S[L]));
                add(fsub(choi::frac(l.X), r.S[R]));
            } else {
                add(fsub(choi::frac(l.Y), r.S[B]));
                add(fsub(choi::frac(l.Y), r.S[T]));
            }
        }
        return out;
    }
    bool part_ok(const DS& Z, const Rect& r, int q, const Rational& t, int part) const {
        std::optional<Rational> s[4];
        for (int j = 0; j < 4; ++j)
            if (!(s[j] = eval(r.S[j], t))) return false;
        if (part == 0) return *s[L] < *s[R] && *s[B] < *s[T];
        auto loc = [&](int w) { return choi::local_coordinates(P_.vertex(w), q, t); };
        if (part <= 4) {
            const int c = part - 1;
            const auto [vs, hs] = corner_sides(c);
            const Rational cx = *s[vs], cy = *s[hs];
            const auto a = loc(Z.cc[c]), b = loc(P_.next(Z.cc[c]));
            return (cx - a.x) * (b.x - a.x) + (cy - a.y) * (b.y - a.y) >= 0 && (cx - b.x) * (a.x - b.x) + (cy - b.y) * (a.y - b.y) >= 0;
        }
        const int sd = part - 5;
        const auto a = loc(Z.sc[sd]);
        if (sd == T || sd == B) return *s[L] < a.x && a.x < *s[R];
        return *s[B] < a.y && a.y < *s[T];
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
            // Only vertices u can see (and u's neighbours, and Z's contacts); below, only edges
            // with a part seen from u. Sound: where feasibility changes between a feasible and
            // an infeasible gap, the limiting rectangle is in P with u on its top side, and the
            // vertex on its side (or the corner on the edge) is on its boundary. The segment
            // from u to that point lies in the rectangle and meets no other vertex or edge (an
            // edge would cross into the rectangle; a vertex on it would be a third vertex on
            // the top side's line, or inside the rectangle), so the point is visible from u.
            // Breakpoints between two feasible or two infeasible gaps only split runs, which
            // are joined again.
            const int u = Z.sc[T];
            for (int w = 0; w < n_; ++w) {
                bool keep = planted() == 4 ? w == u : (w == u || w == P_.next(u) || w == P_.prev(u) || vis_[u][w]);
                for (int x : Z.sc) keep = keep || x == w;
                if (keep) ws.push_back(w);
            }
        }
        for (int w : ws) {
            const auto l = V(w, q);
            for (int s : {L, R}) add(fsub(choi::frac(l.X), r.S[s]));
            for (int s : {B, T}) add(fsub(choi::frac(l.Y), r.S[s]));
        }
        for (int c = 0; c < 4; ++c) {
            const auto [vs, hs] = corner_sides(c);
            if (!contacts_only)
                for (int e = 0; e < n_; ++e)
                    if (sees_edge_[Z.sc[T]][e] && planted() != 1) out.push_back(corner_line(r.S[vs], r.S[hs], V(e, q), V(P_.next(e), q)));
            if (Z.cc[c] >= 0)
                for (int w : {Z.cc[c], P_.next(Z.cc[c])}) {
                    const auto l = V(w, q);
                    add(fsub(r.S[vs], choi::frac(l.X)));
                    add(fsub(r.S[hs], choi::frac(l.Y)));
                }
        }
        return out;
    }

    // How the rectangle `box` (left, bottom, right, top in chart q at t0) stands with respect
    // to Z (issue #44, hand-over checks): NotMember if Gamma_{t0}(Z) is not that box;
    // LocalMax if it is one of local_maxima(Z); NotLMR if Z's rectangle lies in P on an open
    // interval next to t0 on which the area grows away from t0 (its contacts may be lost
    // there; so the rectangle is not a local maximum of the area over P's rectangles); Other
    // otherwise.
    enum class Standing { NotMember, LocalMax, NotLMR, Other };
    Standing classify_at(const DS& Z, int q, const RealRoot& t0, const std::array<choi::FieldValue, 4>& box) const {
        const Rect r = rectangle(Z, q);
        if (!r.ok) return Standing::NotMember;
        const int order[4] = {L, B, R, T};
        for (int k = 0; k < 4; ++k) {
            const Frac& f = r.S[order[k]];
            if (choi::sign_at(f.D, t0) == 0 || sgn(choi::value_at(f, t0) - box[static_cast<size_t>(k)]) != 0)
                return Standing::NotMember;
        }
        // The nearest breakpoints on each side; the chart's formulas extend to t < 0.
        std::optional<RealRoot> below, above;
        for (Poly p0 : breakpoints(Z, r, q, false)) {
            const Poly p = choi::trim(p0);
            if (p.size() < 2) continue;
            for (const auto& x : RealRoot::real_roots(p)) {
                if (x < t0 && (!below || x > *below)) below = x;
                if (x > t0 && (!above || x < *above)) above = x;
            }
        }
        const Rational lo = below ? choi::rational_between(*below, t0) : choi::rational_strictly_below(t0);
        const Rational hi = above ? choi::rational_between(t0, *above) : choi::rational_strictly_above(t0);
        const Frac A = area(r);
        const Poly g = choi::trim(choi::derivative(A.N) * A.D - A.N * choi::derivative(A.D));
        // Z's rectangle next to t0 need only lie in P (its contacts may be lost): a larger
        // rectangle in P arbitrarily close is enough.
        auto in_p = [&](const Rational& t) {
            std::optional<Rational> v[4];
            for (int k = 0; k < 4; ++k)
                if (!(v[k] = eval(r.S[k], t))) return false;
            return *v[L] < *v[R] && *v[B] < *v[T] && box_in_polygon(*v[L], *v[B], *v[R], *v[T], q, t);
        };
        if (in_p(hi) && choi::sign_after(g, t0) > 0) return Standing::NotLMR;
        // The sign of g just before t0, from a rational between t0 and g's nearest root below.
        int g_before = 0;
        if (!g.empty()) {
            std::optional<RealRoot> gb;
            if (g.size() >= 2)
                for (const auto& x : RealRoot::real_roots(g))
                    if (x < t0 && (!gb || x > *gb)) gb = x;
            g_before = sgn(eval(g, gb ? choi::rational_between(*gb, t0) : choi::rational_strictly_below(t0)));
        }
        if (in_p(lo) && g_before < 0) return Standing::NotLMR;
        for (const auto& m : local_maxima(Z))
            if (((m.th.quadrant() % 4) + 4) % 4 == q && m.th.t == t0) return Standing::LocalMax;
        return Standing::Other;
    }

    // For a DS whose corner is pinned at a vertex w (a B3 endpoint shape, Z.shape >= 0), at
    // chart q, t0: whether moving that corner from w along one of w's two edges, with the
    // other sides fixed, gives a larger rectangle still in P with its side contacts strictly
    // inside their sides. Tested exactly in Q(t0) at the moves s = 2^-16, 2^-24, 2^-32, 2^-40
    // of the edge (all four must pass): evidence, not a proof, that the pinned rectangle is not
    // a local maximum over P's rectangles (issue #44).
    bool slides_to_larger(const DS& Z, int q, const RealRoot& t0) const {
        if (Z.shape < 0) return false;
        const Rect r = rectangle(Z, q);
        if (!r.ok) return false;
        using FV = choi::FieldValue;
        const FV t = t0.is_rational() ? FV(t0.rational_value()) : FV::generator(t0);
        const int c = Z.shape / 2;
        const int w = Z.shape % 2 == 0 ? Z.cc[c] : P_.next(Z.cc[c]);
        const auto [vs, hs] = corner_sides(c);
        FV S0[4];
        for (int k = 0; k < 4; ++k) {
            const auto v = eval(r.S[k], t);
            if (!v) return false;
            S0[k] = *v;
        }
        const FV area0 = (S0[R] - S0[L]) * (S0[T] - S0[B]);
        const auto W = choi::local_coordinates(P_.vertex(w), q, t);
        for (int o : {P_.prev(w), P_.next(w)}) {
            const auto O = choi::local_coordinates(P_.vertex(o), q, t);
            bool all = true;
            for (int k : {16, 24, 32, 40}) {
                const Rational s = Rational(1) / Rational(mpz_class(1) << k);
                FV S[4] = {S0[0], S0[1], S0[2], S0[3]};
                S[vs] = W.x + FV(s) * (O.x - W.x);
                S[hs] = W.y + FV(s) * (O.y - W.y);
                bool ok = S[L] < S[R] && S[B] < S[T] && (S[R] - S[L]) * (S[T] - S[B]) > area0;
                for (int side = 0; side < 4 && ok; ++side) {
                    if (Z.sc[side] < 0) continue;
                    const auto a = choi::local_coordinates(P_.vertex(Z.sc[side]), q, t);
                    ok = (side == T || side == B) ? (S[L] < a.x && a.x < S[R]) : (S[B] < a.y && a.y < S[T]);
                }
                if (!ok || !box_in_polygon(S[L], S[B], S[R], S[T], q, t)) {
                    all = false;
                    break;
                }
            }
            if (all) return true;
        }
        return false;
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
        using clk = std::chrono::steady_clock;
        auto secs = [](clk::time_point a) { return std::chrono::duration<double>(clk::now() - a).count(); };
        bool contact_stage = false;
        std::map<Poly, std::vector<RealRoot>> cache;  // positive roots, per chart
        auto roots_of = [&](const std::vector<Poly>& ps) {
            std::vector<RealRoot> rs{RealRoot(Rational(0))};
            std::set<Poly> seen;
            (contact_stage ? stats_.contact_polys : stats_.full_polys) += static_cast<long>(ps.size());
            for (Poly p : ps) {
                p = choi::trim(p);
                if (p.size() < 2) continue;
                const Rational lead = p.back();
                for (auto& c : p) c /= lead;
                if (!seen.insert(p).second) continue;
                auto it = cache.find(p);
                if (it == cache.end()) {
                    ++(contact_stage ? stats_.contact_isolated : stats_.full_isolated);
                    std::vector<RealRoot> pos;
                    for (auto& x : RealRoot::real_roots(p))
                        if (x > RealRoot(Rational(0))) pos.push_back(x);
                    it = cache.emplace(p, std::move(pos)).first;
                }
                rs.insert(rs.end(), it->second.begin(), it->second.end());
            }
            std::sort(rs.begin(), rs.end());
            rs.erase(std::unique(rs.begin(), rs.end()), rs.end());
            return rs;
        };
        auto sample = [](const std::vector<RealRoot>& rs, size_t i) {
            return i + 1 == rs.size() ? choi::rational_between(rs[i], RealRoot(Rational(static_cast<long>(rs[i].approx()) + 2)))
                                      : choi::rational_between(rs[i], rs[i + 1]);
        };
        const auto t_all = clk::now();
        // Per chart reaching the full stage: breakpoints and gap feasibility (singletons).
        std::array<std::vector<RealRoot>, 4> RS;
        std::array<std::vector<char>, 4> FE;
        for (int q = 0; q < 4; ++q) {
            auto t1 = clk::now();
            const bool possible = pairs_possible(Z, q);
            stats_.pairs_s += secs(t1);
            const bool dbg = debug_;
            if (!possible) {
                if (dbg) std::cerr << "  chart " << q << ": ruled out by pairs\n";
                ++stats_.pair_rejected;
                continue;
            }
            t1 = clk::now();
            rc[q] = rectangle(Z, q);
            stats_.rectangle_s += secs(t1);
            if (!rc[q].ok) continue;
            ++stats_.charts;
            A[q] = area(rc[q]);
            g[q] = choi::trim(choi::derivative(A[q].N) * A[q].D - A[q].N * choi::derivative(A[q].D));
            cache.clear();
            {
                t1 = clk::now();
                contact_stage = true;
                bool parts_ok = true;
                for (int part : parts(Z)) {
                    const auto rs = roots_of(part_polys(Z, rc[q], q, part));
                    bool any = false;
                    for (size_t i = 0; i < rs.size() && !any; ++i) any = part_ok(Z, rc[q], q, sample(rs, i), part);
                    if (!any) {
                        if (dbg) std::cerr << "  chart " << q << ": part " << part << " never holds\n";
                        parts_ok = false;
                        break;
                    }
                }
                if (!parts_ok) {
                    contact_stage = false;
                    ++stats_.part_rejected;
                    stats_.contact_s += secs(t1);
                    continue;
                }
                const auto rs = roots_of(breakpoints(Z, rc[q], q, true));
                contact_stage = false;
                bool any = false;
                for (size_t i = 0; i < rs.size() && !any; ++i) any = feasible_at(Z, rc[q], q, sample(rs, i), true);
                stats_.contact_s += secs(t1);
                if (dbg) std::cerr << "  chart " << q << ": joint contact stage " << any << "\n";
                if (!any) continue;
            }
            ++stats_.contact_charts;
            t1 = clk::now();
            const auto rs = roots_of(breakpoints(Z, rc[q], q, false));
            stats_.roots_s += secs(t1);
            t1 = clk::now();
            RS[q] = rs;
            FE[q].assign(rs.size(), 0);
            for (size_t i = 0; i < rs.size(); ++i) {
                const bool last = i + 1 == rs.size();
                ++stats_.samples;
                if (!feasible_at(Z, rc[q], q, sample(rs, i))) continue;
                FE[q][i] = 1;
                ++stats_.runs;
                if (!runs.empty() && runs.back().q == q && !runs.back().b_inf && runs.back().b == rs[i])
                    runs.back().b_inf = last, runs.back().b = last ? rs[i] : rs[i + 1];
                else
                    runs.push_back({q, rs[i], last ? rs[i] : rs[i + 1], last});
            }
            stats_.sample_s += secs(t1);
        }
        if (debug_)
            for (const auto& r : runs)
                std::cerr << "  run chart " << r.q << " t " << r.a.approx() << " to " << (r.b_inf ? std::string("inf") : std::to_string(r.b.approx()))
                          << "\n";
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
            // A run reaching t = infinity in chart q - 1 ends at t = 0 of chart q, whose
            // rectangle was not computed if the pair conditions ruled chart q out.
            if (A[q].D.empty()) {
                rc[q] = rectangle(Z, q);
                if (!rc[q].ok) return std::nullopt;
                A[q] = area(rc[q]);
            }
            if (choi::sign_at(A[q].D, t) == 0) return std::nullopt;
            RealRoot v = choi::value_at(A[q], t).to_root();
            if (!(v > RealRoot(Rational(0)))) return std::nullopt;  // no rectangle (a degenerate side)
            return v;
        };
        std::vector<LocalMax> out;
        auto push = [&](int q, const RealRoot& t, bool endpoint) {
            const auto v = value(q, t);
            if (debug_)
                std::cerr << "  push chart " << q << " t " << t.approx() << (endpoint ? " end" : "") << ": "
                          << (v ? std::to_string(v->approx()) : std::string("no value")) << "\n";
            if (v) out.push_back({Z, Angle(q, t), *v, endpoint});
        };
        // Singletons (issue #42): a breakpoint with infeasible gaps on both sides, feasible
        // itself, tested exactly in Q(t). Filter: the contact conditions hold on a gap next to
        // it (the strict ones hold near it; a closed corner condition fails on one side only,
        // unless two corners reach edge endpoints at the same angle, which is not handled).
        for (int q = 0; q < 4; ++q)
            for (size_t i = 0; i < RS[q].size(); ++i) {
                const int pq = (q + 3) % 4;
                const bool before = i > 0 ? FE[q][i - 1] != 0 : (!FE[pq].empty() && FE[pq].back() != 0);
                if (before || FE[q][i]) continue;
                auto contacts = [&](int cq, size_t k) { return feasible_at(Z, rc[cq], cq, sample(RS[cq], k), true); };
                const bool c_before = i > 0 ? contacts(q, i - 1) : (!RS[pq].empty() && contacts(pq, RS[pq].size() - 1));
                if (!c_before && !contacts(q, i)) continue;
                const RealRoot& t0 = RS[q][i];
                const bool feasible = t0.is_rational() ? feasible_at(Z, rc[q], q, t0.rational_value())
                                                       : feasible_at(Z, rc[q], q, choi::FieldValue::generator(t0));
                if (feasible) {
                    const size_t k = out.size();
                    push(q, t0, true);
                    if (out.size() > k) out.back().singleton = true;
                }
            }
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
        stats_.maxima_s += secs(t_all);
        return out;
    }

    const prs::SimplePolygon& polygon() const { return P_; }
    const Stats& stats() const { return stats_; }
    void set_debug(bool on) const { debug_ = on; }  // print why each chart is ruled out

   private:
    const prs::SimplePolygon& P_;
    int n_;
    std::vector<std::vector<char>> vis_, sees_edge_;
    mutable Stats stats_;
    mutable bool debug_ = false;
    mutable std::map<Poly, std::vector<RealRoot>> pair_cache_;
    mutable std::map<std::pair<int, int>, PairTable> pair_tables_;  // (u, chart)
};

}  // namespace pref
