// Real roots and field values on FLINT, checked against ProjectMIR's independent exact
// algebraic layer (Sturm sequences on Boost rationals) when its sources are available:
// the same real roots in the same order, the same signs of polynomials at each root,
// and the same order between roots of different polynomials. Without ProjectMIR, the
// self-consistency checks still run.
#include "choi/algebraic.hpp"

#ifdef CHOI_CROSSCHECK_PROJECTMIR
#include "event_angle.hpp"
#endif

#include <iostream>
#include <random>
#include <string>

using choi::FieldValue;
using choi::Rational;
using choi::RealRoot;

static long failures = 0, checks = 0;
static void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 10) std::cerr << "FAILED: " << what << "\n";
}

int main() {
    std::mt19937_64 g(9);
    std::uniform_int_distribution<int> coef(-6, 6), deg(1, 5);
    struct Poly {
        std::vector<Rational> c;
        std::vector<RealRoot> roots;
    };
    std::vector<Poly> polys;
    for (int k = 0; k < 400; ++k) {
        Poly p;
        const int d = deg(g);
        for (int i = 0; i <= d; ++i) p.c.push_back(Rational(coef(g), static_cast<int>(1 + g() % 3)));
        if (p.c.back() == 0) p.c.back() = 1;
        // Sometimes a square factor or a rational root, to exercise repeated and rational roots.
        if (k % 7 == 0) {
            std::vector<Rational> sq(2 * p.c.size() - 1, 0);
            for (size_t i = 0; i < p.c.size(); ++i)
                for (size_t j = 0; j < p.c.size(); ++j) sq[i + j] += p.c[i] * p.c[j];
            p.c = sq;
        }
        if (k % 5 == 0) {  // multiply by (x - 1/2)
            std::vector<Rational> m(p.c.size() + 1, 0);
            for (size_t i = 0; i < p.c.size(); ++i) {
                m[i + 1] += p.c[i];
                m[i] -= p.c[i] * Rational(1, 2);
            }
            p.c = m;
        }
        p.roots = RealRoot::real_roots(p.c);
        polys.push_back(std::move(p));
    }
    for (size_t k = 0; k < polys.size(); ++k) {
        const auto& p = polys[k];
        for (size_t i = 0; i < p.roots.size(); ++i) {
            check(sgn(FieldValue::polynomial(p.c, p.roots[i])) == 0, "root of its polynomial");
            if (i + 1 < p.roots.size()) check(p.roots[i] < p.roots[i + 1], "roots strictly increasing");
        }
        if (k % 5 == 0) {
            bool half = false;
            for (const auto& r : p.roots) half = half || (r.is_rational() && r.rational_value() == Rational(1, 2));
            check(half, "rational root 1/2 found exactly");
        }
    }
    // Field arithmetic: (a + b r)(c + d r) evaluated two ways; distributivity; sign of r^2 - r*r.
    for (const auto& p : polys) {
        for (const auto& r : p.roots) {
            const FieldValue x = FieldValue::generator(r);
            const FieldValue a(Rational(static_cast<int>(coef(g)), 3)), b(Rational(static_cast<int>(coef(g)), 5));
            check(sgn(x * x - x * x) == 0, "x*x - x*x == 0");
            check(sgn((a + b * x) * (a - b * x) - (a * a - b * b * x * x)) == 0, "difference of squares");
            check(compare(x, FieldValue(r.approx() > 0 ? Rational(-1000) : Rational(1000))) == (r.approx() > 0 ? 1 : -1),
                  "comparison with a far rational");
        }
    }
#ifdef CHOI_CROSSCHECK_PROJECTMIR
    namespace pm = projectmir::detail::events;
    auto to_pm = [](const std::vector<Rational>& c) {
        pm::AlgebraicRoot::Polynomial q;
        for (const auto& x : c)
            q.emplace_back(pm::ExactRational(pm::ExactInteger(x.get_num().get_str().c_str()), pm::ExactInteger(x.get_den().get_str().c_str())));
        while (!q.empty() && q.back() == 0) q.pop_back();
        return q;
    };
    std::vector<std::vector<pm::AlgebraicRoot>> pm_roots;
    for (const auto& p : polys) pm_roots.push_back(pm::AlgebraicRoot::real_roots(to_pm(p.c)));
    for (size_t k = 0; k < polys.size(); ++k) {
        check(pm_roots[k].size() == polys[k].roots.size(), "same number of real roots as ProjectMIR");
        if (pm_roots[k].size() != polys[k].roots.size()) continue;
        // Signs of other polynomials at each root.
        for (size_t i = 0; i < polys[k].roots.size(); ++i) {
            for (int t = 0; t < 6; ++t) {
                const auto& q = polys[(k + 1 + 37 * t) % polys.size()].c;
                const int s1 = sgn(FieldValue::polynomial(q, polys[k].roots[i]));
                const int s2 = pm_roots[k][i].sign_at(to_pm(q));
                check(s1 == s2, "sign of a polynomial at a root matches ProjectMIR");
            }
        }
        // Order against roots of another polynomial.
        const size_t m = (k * 13 + 5) % polys.size();
        if (pm_roots[m].size() != polys[m].roots.size()) continue;
        for (size_t i = 0; i < polys[k].roots.size(); ++i)
            for (size_t j = 0; j < polys[m].roots.size(); ++j)
                check(compare(polys[k].roots[i], polys[m].roots[j]) == compare(pm_roots[k][i], pm_roots[m][j]),
                      "order of roots of different polynomials matches ProjectMIR");
    }
    std::cout << "cross-checked against ProjectMIR\n";
#else
    std::cout << "ProjectMIR sources not found: cross-check skipped\n";
#endif
    std::cout << "test_algebraic: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
