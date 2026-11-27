// A shared engine for the types read from the double staircase of u (C and D, Section 5): the
// rotation is split into windows between consecutive events; in each window a generator lists
// the candidate rectangle families, each with its sides and the sign conditions under which
// it lies in P; the engine finds the closed intervals on which each family is feasible (exact
// roots of the conditions), merges them across windows per family, and reports the local
// maxima of the area on each interval as for type B (spec/03 3.9).
#pragma once

#include "choi/type_b.hpp"

#include <functional>

namespace choi {

// N/D with the common factor of N and D cancelled (FLINT's polynomial gcd). A side written as
// a composition, such as the x on an edge of a point taken on the same edge, has a removable
// singularity where that edge is horizontal; cancelling removes it.
inline Frac reduced(const Frac& f) {
    if (f.N.empty()) return {Poly{}, Poly{Rational(1)}};
    fmpq_poly_t n, d, g;
    fmpq_poly_init(n);
    fmpq_poly_init(d);
    fmpq_poly_init(g);
    auto load = [](fmpq_poly_t out, const Poly& p) {
        fmpq_t c;
        fmpq_init(c);
        for (size_t i = 0; i < p.size(); ++i) {
            detail::to_fmpq(c, p[i]);
            fmpq_poly_set_coeff_fmpq(out, static_cast<slong>(i), c);
        }
        fmpq_clear(c);
    };
    auto store = [](const fmpq_poly_t in) {
        Poly p;
        fmpq_t c;
        fmpq_init(c);
        for (slong i = 0; i <= fmpq_poly_degree(in); ++i) {
            fmpq_poly_get_coeff_fmpq(c, in, i);
            p.push_back(detail::from_fmpq(c));
        }
        fmpq_clear(c);
        return trim(p);
    };
    load(n, f.N);
    load(d, f.D);
    fmpq_poly_gcd(g, n, d);
    if (fmpq_poly_degree(g) > 0) {
        fmpq_poly_div(n, n, g);
        fmpq_poly_div(d, d, g);
    }
    Frac out{store(n), store(d)};
    fmpq_poly_clear(n);
    fmpq_poly_clear(d);
    fmpq_poly_clear(g);
    return out;
}

struct Family {
    std::vector<int> id;                                   // identity: type, contacts, edges
    std::function<std::array<Frac, 4>(int)> rect;          // left, bottom, right, top in chart c
    std::function<std::vector<Poly>(int)> conditions;      // each >= 0 within the window
};

struct LocalMaxF {
    std::vector<int> id;
    Angle th;
    RealRoot area;
    bool endpoint = false;
    std::array<FieldValue, 4> box;  // left, bottom, right, top at th
};

// Coordinates in chart c as rational functions of t, and the helpers the generators share.
struct Charts {
    const prs::SimplePolygon& P;
    Frac X(int w, int c) const { return frac(local_lin(P.vertex(w), c).X); }
    Frac Y(int w, int c) const { return frac(local_lin(P.vertex(w), c).Y); }
    Frac x_on(int e, int c, const Frac& y) const { return b_detail::x_on_edge_at(P, e, c, y); }
    Frac y_on(int e, int c, const Frac& x) const {
        const LocalLin E1 = local_lin(P.vertex(e), c), E2 = local_lin(P.vertex(P.next(e)), c);
        const Poly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
        return {E1.Y * dX * x.D + (x.N - E1.X * x.D) * dY, dX * x.D};
    }
    static Poly ge(const Frac& a, const Frac& b) {  // a >= b
        const Frac d = b_detail::frac_sub(a, b);
        return d.N * d.D;
    }
    Poly side(int e, int c, const Frac& x, const Frac& y) const { return b_detail::side_poly(P, e, c, x, y); }
    static Frac mid(const Frac& a, const Frac& b) { return {a.N * b.D + b.N * a.D, a.D * b.D * Poly{Rational(2)}}; }
};

class FamilyEngine {
   public:
    using Generator = std::function<void(const DoubleStaircase&, const Angle& sample, std::vector<Family>&)>;
    FamilyEngine(const EventMap& M, int u, const Generator& gen) {
        DoubleStaircase ds(M, u);
        Angle th = ds.start();
        for (;;) {
            const auto nx = ds.peek();
            const Angle until = nx ? *nx : ds.end();
            if (th < until) window(ds, th, until, gen);
            if (!nx) break;
            th = until;
            while (ds.peek() && *ds.peek() == until) ds.process_next();
        }
        for (const auto& [id, iv] : feasible_)
            for (const auto& [a, b] : iv.v)
                if (a < b) maxima_on(families_.at(id), a, b);
    }
    const std::vector<LocalMaxF>& maxima() const { return out_; }

   private:
    void window(const DoubleStaircase& ds, const Angle& a, const Angle& b, const Generator& gen) {
        std::vector<Family> found;
        gen(ds, angle_between(a, b), found);
        for (const Family& f : found) {
            b_detail::Intervals iv;
            for (int qq = a.q; qq <= b.q; ++qq) {
                const bool first = qq == a.q, last = qq == b.q;
                const RealRoot lo = first ? a.t : RealRoot(Rational(0));
                if (last && !(lo < b.t)) continue;
                const auto conds = f.conditions(qq);
                std::vector<RealRoot> cuts{lo};
                for (const Poly& g0 : conds) {
                    const Poly g = trim(g0);
                    if (g.size() >= 2)
                        for (const auto& r : RealRoot::real_roots(g))
                            if (r > lo && (!last || r < b.t)) cuts.push_back(r);
                }
                std::sort(cuts.begin(), cuts.end());
                cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
                for (size_t i = 0; i < cuts.size(); ++i) {
                    const bool tail = i + 1 == cuts.size();
                    const Rational x = tail ? (last ? rational_between(cuts[i], b.t) : b_detail::rational_above(cuts[i]))
                                            : rational_between(cuts[i], cuts[i + 1]);
                    bool ok = true;
                    for (const Poly& g : conds) ok = ok && sgn(b_detail::eval_poly(g, x)) >= 0;
                    if (ok)
                        iv.add(Angle(qq, cuts[i]), tail ? (last ? b : Angle(qq + 1, Rational(0))) : Angle(qq, cuts[i + 1]));
                }
            }
            if (iv.v.empty()) continue;
            families_.emplace(f.id, f);
            for (const auto& [x, y] : iv.v) feasible_[f.id].add(x, y);
        }
    }
    std::array<Frac, 4> sides(const Family& f, int c) const {
        auto r = f.rect(c);
        for (Frac& x : r) x = reduced(x);
        return r;
    }
    Frac area(const Family& f, int c) const {
        const auto r = sides(f, c);
        const Frac w = b_detail::frac_sub(r[2], r[0]), h = b_detail::frac_sub(r[3], r[1]);
        return reduced(Frac{w.N * h.N, w.D * h.D * Poly{Rational(1), Rational(0), Rational(1)}});
    }
    void maxima_on(const Family& f, const Angle& a, const Angle& b) {
        auto push = [&](int qq, const RealRoot& t, bool endpoint) {
            const auto r = sides(f, qq);
            // A limit where a side is undefined (an edge holding a foot turns parallel to the top
            // line at an end of I) is not a rectangle.
            for (const Frac& x : r)
                if (sign_at(x.D, t) == 0) return;
            out_.push_back({f.id, Angle(qq, t), value_at(area(f, qq), t).to_root(), endpoint,
                            {value_at(r[0], t), value_at(r[1], t), value_at(r[2], t), value_at(r[3], t)}});
        };
        for (int qq = a.q; qq <= b.q; ++qq) {
            const Frac A = area(f, qq);
            const Poly g = trim(derivative(A.N) * A.D - A.N * derivative(A.D));
            const bool first = qq == a.q, last = qq == b.q;
            const RealRoot lo = first ? a.t : RealRoot(Rational(0));
            if (last && lo > b.t) continue;
            if (!first && b_detail::sign_before(g, lo) > 0 && sign_after(g, lo) < 0 && (!last || lo < b.t)) push(qq, lo, false);
            if (g.size() >= 2)
                for (const auto& x : RealRoot::real_roots(g)) {
                    if (!(x > lo) || (last && !(x < b.t))) continue;
                    if (b_detail::sign_before(g, x) > 0 && sign_after(g, x) < 0) push(qq, x, false);
                }
            if (first && sign_after(g, a.t) <= 0) push(qq, a.t, true);
            if (last && b_detail::sign_before(g, b.t) >= 0) push(qq, b.t, true);
        }
    }

    std::map<std::vector<int>, Family> families_;
    std::map<std::vector<int>, b_detail::Intervals> feasible_;
    std::vector<LocalMaxF> out_;
};

}  // namespace choi
