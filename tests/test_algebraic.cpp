// Real roots and field values on FLINT, checked against ProjectMIR's independent exact
// algebraic layer (Sturm sequences on Boost rationals) when its sources are available:
// the same real roots in the same order, the same signs of polynomials at each root,
// and the same order between roots of different polynomials. Without ProjectMIR, the
// self-consistency checks still run.
#include "choi/algebraic.hpp"
#include "choi/families.hpp"
#include "choi/rotation.hpp"

#ifdef CHOI_CROSSCHECK_PROJECTMIR
#include "event_angle.hpp"
#endif

#include <cmath>
#include <iostream>
#include <optional>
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
        const auto ref = RealRoot::real_roots_reference(p.c);
        check(p.roots == ref, "real_roots matches real_roots_reference on random poly " + std::to_string(k));
        const auto nn = RealRoot::nonneg_real_roots(p.c);
        std::vector<RealRoot> expected_nn;
        const RealRoot zero(Rational(0));
        for (const auto& r : ref)
            if (r >= zero) expected_nn.push_back(r);
        check(nn == expected_nn, "nonneg_real_roots matches {r >= 0} on random poly " + std::to_string(k));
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
    // t^2 + 1 divided out before factoring (issue #160): random polynomials times (1 + t^2), some
    // also times rational linear factors, repeated factors, a zero root or a second 1 + t^2,
    // against real_roots_reference, for real_roots and nonneg_real_roots.
    {
        auto mul = [](const std::vector<Rational>& a, const std::vector<Rational>& b) {
            std::vector<Rational> out(a.size() + b.size() - 1, Rational(0));
            for (size_t i = 0; i < a.size(); ++i)
                for (size_t j = 0; j < b.size(); ++j) out[i + j] += a[i] * b[j];
            return out;
        };
        const std::vector<Rational> circle{Rational(1), Rational(0), Rational(1)};
        int cases = 0;
        for (int trial = 0; trial < 600; ++trial) {
            std::vector<Rational> r(static_cast<size_t>(1 + g() % 6));
            for (auto& x : r) {
                x = Rational(static_cast<long>(g() % 2001) - 1000, static_cast<long>(1 + g() % 50));
                x.canonicalize();
            }
            if (r.back() == 0) r.back() = 1;
            std::vector<Rational> c = mul(r, circle);
            if (trial % 3 == 0) {
                Rational root(static_cast<long>(g() % 41) - 20, static_cast<long>(1 + g() % 7));
                root.canonicalize();
                c = mul(c, {-root, Rational(1)});
            }
            if (trial % 5 == 0) c = mul(c, r);                 // a repeated factor
            if (trial % 7 == 0) c = mul(c, {Rational(0), Rational(1)});  // a zero root
            if (trial % 11 == 0) c = mul(c, circle);           // (1 + t^2)^2
            const auto ref = RealRoot::real_roots_reference(c);
            check(RealRoot::real_roots(c) == ref, "real_roots with a 1 + t^2 factor differs from the reference");
            std::vector<RealRoot> ref_nonneg;
            for (const auto& x : ref)
                if (!(x < RealRoot(Rational(0)))) ref_nonneg.push_back(x);
            check(RealRoot::nonneg_real_roots(c) == ref_nonneg, "nonneg_real_roots with a 1 + t^2 factor differs from the reference");
            ++cases;
        }
        check(cases == 600, "1 + t^2 stripping: cases ran");
    }
    // Issue #102 differential tests for real_roots / nonneg_real_roots against real_roots_reference:
    // repeated factors, zero roots with multiplicity, negative-only / zero-only / no-real roots,
    // products of irreducible cubics and quartics, reducible quadratics with square discriminants,
    // and large coefficients.
    {
        auto poly_mul = [](const std::vector<Rational>& a, const std::vector<Rational>& b) {
            std::vector<Rational> out(a.size() + b.size() - 1, Rational(0));
            for (size_t i = 0; i < a.size(); ++i)
                for (size_t j = 0; j < b.size(); ++j) out[i + j] += a[i] * b[j];
            return out;
        };
        auto poly_pow = [&](const std::vector<Rational>& base, int exp) {
            std::vector<Rational> out{Rational(1)};
            for (int i = 0; i < exp; ++i) out = poly_mul(out, base);
            return out;
        };
        const RealRoot zero(Rational(0));
        auto check_root_diff = [&](const std::string& label, const std::vector<Rational>& c) {
            const auto got = RealRoot::real_roots(c);
            const auto ref = RealRoot::real_roots_reference(c);
            check(got == ref, label + ": real_roots differs from real_roots_reference");
            const auto nn = RealRoot::nonneg_real_roots(c);
            std::vector<RealRoot> expected_nn;
            for (const auto& r : ref)
                if (r >= zero) expected_nn.push_back(r);
            check(nn == expected_nn, label + ": nonneg_real_roots differs from {r in real_roots : r >= 0}");
        };
        // 1. Repeated factors: (x - 1)^2 (x^2 - 2)^3, (x + 3)^3 (2x - 1)^2, (x^2 + 1)^2 (x - 5)^3.
        check_root_diff("repeated (x-1)^2(x^2-2)^3", poly_mul(poly_pow({-1, 1}, 2), poly_pow({-2, 0, 1}, 3)));
        check_root_diff("repeated (x+3)^3(2x-1)^2", poly_mul(poly_pow({3, 1}, 3), poly_pow({-1, 2}, 2)));
        check_root_diff("repeated (x^2+1)^2(x-5)^3", poly_mul(poly_pow({1, 0, 1}, 2), poly_pow({-5, 1}, 3)));
        // 2. Root at 0 with multiplicity (including zero-only and negative+zero-only).
        check_root_diff("zero x", {0, 1});
        check_root_diff("zero x^3", {0, 0, 0, 1});
        check_root_diff("zero x^4(x^2+1)", poly_mul({0, 0, 0, 0, 1}, {1, 0, 1}));
        check_root_diff("zero+neg x^2(x+2)^2(x+5)", poly_mul(poly_mul({0, 0, 1}, poly_pow({2, 1}, 2)), {5, 1}));
        check_root_diff("zero+mixed x^2(x-2)(x+5)^2", poly_mul(poly_mul({0, 0, 1}, {-2, 1}), poly_pow({5, 1}, 2)));
        // 3. Negative-only and no-real-root polynomials.
        check_root_diff("neg-only (x+1)(x+3)^2(x^2+4x+5)",
                        poly_mul(poly_mul({1, 1}, poly_pow({3, 1}, 2)), {5, 4, 1}));
        check_root_diff("neg-only cubic x^3+3x^2+4x+2", {2, 4, 3, 1});
        check_root_diff("no-real x^4+x^2+1", {1, 0, 1, 0, 1});
        check_root_diff("no-real (x^2+1)(x^2+2x+5)", poly_mul({1, 0, 1}, {5, 2, 1}));
        // 4. Products of irreducible cubics and quartics with 0, 1, or 3 real roots.
        check_root_diff("cubics (x^3-2)(x^3-3x-1)", poly_mul({-2, 0, 0, 1}, {-1, -3, 0, 1}));
        check_root_diff("quartics (x^4+x^2+1)(x^4-5x^2+2)", poly_mul({1, 0, 1, 0, 1}, {2, 0, -5, 0, 1}));
        check_root_diff("cubic*quartic*cubic",
                        poly_mul(poly_mul({1, -3, 0, 1}, {1, 0, -4, 0, 1}), {2, 0, 0, 1}));
        // 5. Reducible quadratics with square discriminants (positive, negative, mixed, double).
        check_root_diff("quad square disc 6x^2-5x+1", {1, -5, 6});
        check_root_diff("quad square disc 12x^2+7x+1", {1, 7, 12});
        check_root_diff("quad square disc 6x^2+x-2", {-2, 1, 6});
        check_root_diff("quad double root 4x^2-12x+9", {9, -12, 4});
        check_root_diff("quad double neg root 9x^2+6x+1", {1, 6, 9});
        // 6. Large coefficients (10^15..10^24 scale).
        const mpz_class big12("1000000000000");
        const mpz_class big20("100000000000000000000");
        check_root_diff("large coeff scaled",
                        poly_mul({-Rational(2) * Rational(big20), Rational(0), Rational(big20)},
                                 {-Rational(big12), Rational(1)}));
        check_root_diff("large coeff rational+irrational",
                        poly_mul(poly_mul({Rational(-3), Rational(big12)}, {Rational(7), Rational(big12)}),
                                 {-Rational(big20) - 1, Rational(0), Rational(1)}));
        // 7. 80 randomized structured products of 2-3 factors with multiplicities and optional x^k.
        for (int k = 0; k < 80; ++k) {
            std::vector<Rational> p{Rational(1)};
            const int nfac = 2 + static_cast<int>(g() % 2);
            for (int f = 0; f < nfac; ++f) {
                const int fd = 1 + static_cast<int>(g() % 4);
                std::vector<Rational> fac(static_cast<size_t>(fd + 1));
                for (int i = 0; i <= fd; ++i) fac[static_cast<size_t>(i)] = Rational(coef(g), static_cast<int>(1 + g() % 2));
                if (fac.back() == 0) fac.back() = 1;
                const int mult = (k % 3 == 0 && f == 0) ? 2 : 1;
                p = poly_mul(p, poly_pow(fac, mult));
            }
            if (k % 5 == 0) p = poly_mul(p, poly_pow({0, 1}, 1 + static_cast<int>(g() % 2)));
            check_root_diff("structured random " + std::to_string(k), p);
        }
        // 8. Issue #148: irrational quadratic roots are built from the quadratic formula, not by
        // qqbar_roots_fmpz_poly. They must equal its roots, be valid qqbars (degree 2, real,
        // usable in exact arithmetic), and survive close roots, roots near 0 and huge
        // coefficients, also as a quadratic factor of a higher-degree polynomial.
        auto check_quad = [&](const std::string& label, const std::vector<Rational>& c) {
            check_root_diff(label, c);
            check_root_diff(label + " times (x^3-2)", poly_mul(c, {-2, 0, 0, 1}));
            const auto got = RealRoot::real_roots(c);
            check(got.size() == 2, label + ": two real roots");
            for (const auto& r : got) {
                check(r.degree() == 2 && qqbar_is_real(r.raw()), label + ": a real quadratic irrational");
                check(FieldValue::polynomial(c, r) == FieldValue(0), label + ": f(r) = 0 exactly");
                check(FieldValue::poly_sign(c, r) == 0, label + ": poly_sign(f, r) = 0");
            }
            if (got.size() == 2) {
                // Vieta, in qqbar arithmetic: r1 + r2 = -c1/c2 and r1 r2 = c0/c2.
                RealRoot s, p;
                qqbar_add(s.raw(), got[0].raw(), got[1].raw());
                qqbar_mul(p.raw(), got[0].raw(), got[1].raw());
                check(s == RealRoot(-c[1] / c[2]), label + ": r1 + r2 = -c1/c2");
                check(p == RealRoot(c[0] / c[2]), label + ": r1 r2 = c0/c2");
                check(got[0] < got[1], label + ": roots sorted and distinct");
            }
        };
        const mpz_class big30("1000000000000000000000000000000");
        check_quad("quad x^2-2", {-2, 0, 1});
        check_quad("quad 3x^2-5x-7", {-7, -5, 3});
        check_quad("quad close roots 10^30 +- sqrt2",
                   {Rational(big30 * big30 - 2), -Rational(2) * Rational(big30), Rational(1)});
        check_quad("quad root near 0: x^2 + 10^30 x - 1", {Rational(-1), Rational(big30), Rational(1)});
        check_quad("quad huge leading 10^30 x^2 - 3", {Rational(-3), Rational(0), Rational(big30)});
        check_quad("quad negative roots x^2+5x+3", {3, 5, 1});
        check_quad("quad rational coefficients", {Rational(-7, 3), Rational(1, 5), Rational(2, 9)});
        for (int k = 0; k < 60; ++k) {
            // Dyadic coefficients like those from double coordinates; keep the irrational cases.
            std::vector<Rational> c{Rational(std::ldexp(static_cast<double>(coef(g)), -20) - 0.1 * k - 0.05),
                                    Rational(std::ldexp(static_cast<double>(coef(g)), -30) - 0.37),
                                    Rational(1 + std::ldexp(static_cast<double>(g() % 1000), -10))};
            const Rational disc = c[1] * c[1] - 4 * c[0] * c[2];
            if (disc <= 0 || (mpz_perfect_square_p(disc.get_num_mpz_t()) && mpz_perfect_square_p(disc.get_den_mpz_t())))
                continue;
            check_quad("quad dyadic random " + std::to_string(k), c);
        }
    }
    // local_lin (issue #160) against repeated rotation (X, Y) -> (Y, -X), in every quadrant
    // (negative ones included), with zero coordinates.
    {
        auto naive = [](const prs::Point& p, int quadrant) {
            Rational X = p.x, Y = p.y;
            for (int k = 0; k < ((quadrant % 4) + 4) % 4; ++k) {
                Rational nx = Y, ny = -X;
                X = nx;
                Y = ny;
            }
            return choi::LocalLin{choi::trim({X, Y}), choi::trim({Y, -X})};
        };
        int cases = 0;
        for (int trial = 0; trial < 400; ++trial) {
            auto coord = [&]() { return g() % 3 == 0 ? Rational(0) : Rational(static_cast<long>(g() % 2001) - 1000, 7); };
            const prs::Point p{coord(), coord()};
            for (int q = -5; q <= 5; ++q) {
                const choi::LocalLin got = choi::local_lin(p, q), want = naive(p, q);
                check(got.X == want.X && got.Y == want.Y, "local_lin: differs from repeated rotation");
                ++cases;
            }
        }
        check(cases == 4400, "local_lin: cases ran");
        // corner_on_line_lin (issue #160): the same polynomial as the general corner_on_line,
        // trimmed, for local_lin coordinates (zero coordinates give shorter polynomials).
        int corner_cases = 0;
        for (int trial = 0; trial < 400; ++trial) {
            auto coord = [&]() { return g() % 3 == 0 ? Rational(0) : Rational(static_cast<long>(g() % 2001) - 1000, 7); };
            const prs::Point pt[4] = {{coord(), coord()}, {coord(), coord()}, {coord(), coord()}, {coord(), coord()}};
            for (int q = 0; q < 4; ++q) {
                const choi::LocalLin A = choi::local_lin(pt[0], q), B = choi::local_lin(pt[1], q), E1 = choi::local_lin(pt[2], q),
                                     E2 = choi::local_lin(pt[3], q);
                check(choi::corner_on_line_lin(A.X, B.Y, E1, E2) == choi::trim(choi::corner_on_line(choi::frac(A.X), choi::frac(B.Y), E1, E2)),
                      "corner_on_line_lin: differs from corner_on_line");
                ++corner_cases;
            }
        }
        check(corner_cases == 1600, "corner_on_line_lin: cases ran");
    }
    // reduced with a linear denominator (issue #160): a shared root is divided out, otherwise the
    // fraction comes back unchanged.
    {
        using choi::operator*;
        int shared = 0, kept = 0;
        for (int trial = 0; trial < 300; ++trial) {
            const Rational r(static_cast<long>(g() % 41) - 20, 1 + static_cast<long>(g() % 6));
            const Rational c(static_cast<long>(g() % 9) + 1, 1 + static_cast<long>(g() % 4));
            choi::Poly M{Rational(static_cast<long>(g() % 21) - 10, 3), Rational(static_cast<long>(g() % 21) - 10, 7), Rational(1)};
            const choi::Poly lin{-r, Rational(1)};
            const choi::Poly D = lin * choi::Poly{c};
            const choi::Poly N = trial % 2 == 0 ? choi::trim(lin * M) : choi::trim(M);
            const bool has_root = choi::b_detail::eval_poly(N, r) == 0;
            const choi::Frac out = choi::reduced({N, D});
            if (has_root) {
                ++shared;
                check(out.D.size() == 1 && choi::trim(out.N * D) == choi::trim(N * out.D), "reduced: shared linear factor not divided out");
            } else {
                ++kept;
                check(out.N == N && out.D == D, "reduced: fraction without a shared factor changed");
            }
        }
        check(shared > 100 && kept > 100, "reduced: both cases ran");
    }
    // Issue #165: sign_before from the derivatives at x equals the earlier sampling of p at a
    // rational between x and the nearest real root of p below it, on products with repeated
    // roots at x (rational and irrational), at 0 and nowhere near x.
    {
        auto poly_mul = [](const choi::Poly& a, const choi::Poly& b) {
            choi::Poly out(a.size() + b.size() - 1, Rational(0));
            for (size_t i = 0; i < a.size(); ++i)
                for (size_t j = 0; j < b.size(); ++j) out[i + j] += a[i] * b[j];
            return out;
        };
        auto sampled_sign_before = [](const choi::Poly& p, const RealRoot& x) {
            std::optional<RealRoot> lo;
            for (const auto& r : RealRoot::real_roots(p))
                if (r < x && (!lo || r > *lo)) lo = r;
            const RealRoot a = lo ? *lo : RealRoot(choi::rational_strictly_below(x));
            Rational v = 0;
            const Rational t = choi::rational_between(a, x);
            for (auto it = p.rbegin(); it != p.rend(); ++it) v = v * t + *it;
            return v > 0 ? 1 : v < 0 ? -1 : 0;
        };
        const choi::Poly sqrt2_min{-2, 0, 1};  // x^2 - 2
        const RealRoot sqrt2 = RealRoot::real_roots(sqrt2_min)[1];
        const std::vector<std::pair<RealRoot, choi::Poly>> points{
            {RealRoot(Rational(0)), {0, 1}}, {RealRoot(Rational(3, 7)), {-3, 7}}, {sqrt2, sqrt2_min}};
        std::uniform_int_distribution<int> small(-4, 4);
        long cases = 0;
        for (int k = 0; k < 120; ++k) {
            const auto& [x, factor] = points[static_cast<size_t>(k) % points.size()];
            choi::Poly p{Rational(1 + std::abs(small(g)))};
            if (k % 2) p[0] = -p[0];
            const int mult = k % 4;  // x is a root of multiplicity 0..3
            for (int m = 0; m < mult; ++m) p = poly_mul(p, factor);
            const int extra = 1 + static_cast<int>(g() % 3);
            for (int e = 0; e < extra; ++e) p = poly_mul(p, {Rational(small(g)), Rational(1 + std::abs(small(g)))});
            if (k % 5 == 0) p = poly_mul(p, {1, 0, 1});  // no real roots
            const int got = choi::sign_before(p, x), want = sampled_sign_before(p, x);
            check(got == want && got != 0, "sign_before by derivatives at x, case " + std::to_string(k));
            ++cases;
        }
        check(choi::sign_before(choi::Poly{}, RealRoot(Rational(1))) == 0, "sign_before of the zero polynomial");
        check(choi::sign_before(choi::Poly{Rational(-5)}, sqrt2) == -1, "sign_before of a constant");
        check(cases == 120, "sign_before cases ran");
    }
    // One-pass loading into FLINT (issue #160): load_fmpq_poly equals coefficient-by-coefficient
    // fmpq_poly_set_coeff_fmpq, and load_scaled_fmpz_poly is a positive multiple of its
    // numerator, on integer, rational, non-reduced and negative-denominator inputs, with zero
    // and trailing-zero coefficients, into reused (nonzero) outputs.
    {
        fmpq_poly_t got, want;
        fmpq_poly_init(got);
        fmpq_poly_init(want);
        fmpz_poly_t z, zn;
        fmpz_poly_init(z);
        fmpz_poly_init(zn);
        fmpq_t f;
        fmpq_init(f);
        int cases = 0;
        for (int trial = 0; trial < 2000; ++trial) {
            std::vector<Rational> c(static_cast<size_t>(g() % 8));
            for (auto& x : c) {
                const long num = static_cast<long>(g() % 2001) - 1000;
                long den = trial % 4 == 0 ? 1 : static_cast<long>(1 + g() % (trial % 4 == 1 ? 12 : 100003));
                if (trial % 7 == 3) den = -den;
                mpz_set_si(x.get_num_mpz_t(), num);
                mpz_set_si(x.get_den_mpz_t(), den);  // deliberately not canonicalised
                if (g() % 4 == 0) x = 0;
            }
            fmpq_poly_zero(want);
            for (size_t i = 0; i < c.size(); ++i) {
                choi::detail::to_fmpq(f, c[i]);
                fmpq_poly_set_coeff_fmpq(want, static_cast<slong>(i), f);
            }
            choi::detail::load_fmpq_poly(got, c);
            check(fmpq_poly_equal(got, want) != 0, "load_fmpq_poly: differs from set_coeff loading");
            fmpq_poly_get_numerator(zn, want);
            choi::detail::load_scaled_fmpz_poly(z, c);
            check(fmpz_poly_degree(z) == fmpz_poly_degree(zn), "load_scaled_fmpz_poly: degree");
            if (!fmpz_poly_is_zero(zn)) {
                // z = k * zn for an integer k > 0.
                fmpz_t k, r;
                fmpz_init(k);
                fmpz_init(r);
                fmpz_fdiv_qr(k, r, fmpz_poly_lead(z), fmpz_poly_lead(zn));
                check(fmpz_is_zero(r) && fmpz_sgn(k) > 0, "load_scaled_fmpz_poly: positive integer multiple");
                fmpz_poly_scalar_mul_fmpz(zn, zn, k);
                check(fmpz_poly_equal(z, zn) != 0, "load_scaled_fmpz_poly: multiple of the numerator");
                fmpz_clear(k);
                fmpz_clear(r);
            }
            ++cases;
        }
        fmpq_clear(f);
        fmpz_poly_clear(z);
        fmpz_poly_clear(zn);
        fmpq_poly_clear(got);
        fmpq_poly_clear(want);
        check(cases == 2000, "one-pass loading: cases ran");
    }
    // Issue #102 exact-versus-ball sign, compare_filtered, and poly_sign differential tests:
    // build random expression trees in Q(r) with +, -, *, /, including exact cancellations to 0
    // where ball_ straddles 0 and must fall back to exact evaluation.
    {
        auto exact_sgn_no_ball = [](const FieldValue& v) { return qqbar_sgn_re(v.to_root().raw()); };
        auto exact_cmp_no_ball = [](const FieldValue& v, const RealRoot& b) {
            return qqbar_cmp_re(v.to_root().raw(), b.raw());
        };
        struct GenSpec {
            std::string name;
            std::vector<Rational> minpoly;
        };
        const std::vector<GenSpec> gens{
            {"rational 3/5", {-Rational(3, 5), Rational(1)}},
            {"sqrt(2)", {-2, 0, 1}},
            {"cbrt(2)", {-2, 0, 0, 1}},
            {"cubic x^3-3x-1", {-1, -3, 0, 1}},
            {"quartic x^4-5x^2+2", {2, 0, -5, 0, 1}},
        };
        for (const auto& gs : gens) {
            for (const RealRoot& r : RealRoot::real_roots(gs.minpoly)) {
                const FieldValue x = FieldValue::generator(r);
                auto random_expr = [&](auto&& self, int depth) -> FieldValue {
                    if (depth <= 0) {
                        const int kind = static_cast<int>(g() % 3);
                        if (kind == 0) return x;
                        if (kind == 1) return FieldValue(Rational(coef(g), static_cast<int>(1 + g() % 5)));
                        return FieldValue(Rational(coef(g), 3)) + FieldValue(Rational(coef(g), 2)) * x;
                    }
                    const FieldValue a = self(self, depth - 1);
                    const FieldValue b = self(self, depth - 1);
                    switch (g() % 4) {
                        case 0: return a + b;
                        case 1: return a - b;
                        case 2: return a * b;
                        default: return exact_sgn_no_ball(b) != 0 ? (a / b) : (a + b);
                    }
                };
                auto verify_value = [&](const std::string& tag, const FieldValue& v) {
                    const int es = exact_sgn_no_ball(v);
                    check(sgn(v) == es, gs.name + " " + tag + ": sgn differs from ball-free qqbar sign");
                    const RealRoot vr = v.to_root();
                    check(v.compare_filtered(vr) == 0, gs.name + " " + tag + ": compare_filtered(to_root) != 0");
                    const RealRoot lo(Rational(static_cast<long>(std::floor(vr.approx() * 1000.0)) - 1, 1000));
                    const RealRoot hi(Rational(static_cast<long>(std::ceil(vr.approx() * 1000.0)) + 1, 1000));
                    check(v.compare_filtered(lo) == exact_cmp_no_ball(v, lo),
                          gs.name + " " + tag + ": compare_filtered(lo) mismatch");
                    check(v.compare_filtered(hi) == exact_cmp_no_ball(v, hi),
                          gs.name + " " + tag + ": compare_filtered(hi) mismatch");
                };
                for (int trial = 0; trial < 25; ++trial) {
                    const FieldValue a = random_expr(random_expr, 3);
                    const FieldValue b = random_expr(random_expr, 2);
                    verify_value("expr", a);
                    // Deliberate exact cancellations to 0 after widened ball operations.
                    verify_value("a-a", a - a);
                    if (exact_sgn_no_ball(b) != 0) verify_value("(a*b)/b-a", (a * b) / b - a);
                    verify_value("diff-of-squares", (a + b) * (a - b) - (a * a - b * b));
                    // Minimal polynomial evaluated at r is identically 0, multiplied by random expr.
                    const FieldValue mp = FieldValue::polynomial(gs.minpoly, r);
                    verify_value("minpoly", mp);
                    verify_value("a*minpoly", a * mp);
                }
                // FieldValue::poly_sign vs sgn(FieldValue::polynomial(c, r)): random polynomials and
                // exact multiples of r's minimal polynomial (where exact sign is 0).
                for (int trial = 0; trial < 30; ++trial) {
                    const int d = 1 + static_cast<int>(g() % 5);
                    std::vector<Rational> c(static_cast<size_t>(d + 1));
                    for (int i = 0; i <= d; ++i) c[static_cast<size_t>(i)] = Rational(coef(g), static_cast<int>(1 + g() % 3));
                    check(FieldValue::poly_sign(c, r) == sgn(FieldValue::polynomial(c, r)),
                          gs.name + ": poly_sign differs from sgn(polynomial)");
                    // Exact multiple of minpoly: c * minpoly vanishes at r.
                    std::vector<Rational> prod(c.size() + gs.minpoly.size() - 1, Rational(0));
                    for (size_t i = 0; i < c.size(); ++i)
                        for (size_t j = 0; j < gs.minpoly.size(); ++j) prod[i + j] += c[i] * gs.minpoly[j];
                    check(FieldValue::poly_sign(prod, r) == 0,
                          gs.name + ": poly_sign nonzero on exact multiple of minimal polynomial");
                }
            }
        }
    }
    // no_root_in (issue #150): whenever it claims no root in [a, b] or [a, +infinity), exact
    // isolation must find none there; it must also decide easy cases, and see roots at the ends.
    {
        int claimed = 0, cases = 0, ball_claimed = 0;
        for (int trial = 0; trial < 600; ++trial) {
            // A product of linear factors with rational roots in [-3, 3] times a random factor.
            std::vector<Rational> p{Rational(coef(g), static_cast<int>(1 + g() % 4))};
            if (p[0] == 0) p[0] = 1;
            const int nroots = static_cast<int>(g() % 4);
            for (int r = 0; r < nroots; ++r) {
                const Rational x(static_cast<int>(g() % 13) - 6, 2);
                std::vector<Rational> q(p.size() + 1, Rational(0));
                for (size_t i = 0; i < p.size(); ++i) {
                    q[i + 1] += p[i];
                    q[i] -= p[i] * x;
                }
                p = q;
            }
            const int extra = static_cast<int>(g() % 4);
            std::vector<Rational> f(static_cast<size_t>(extra + 1));
            for (auto& c : f) c = Rational(coef(g), static_cast<int>(1 + g() % 3));
            if (f.back() == 0) f.back() = 1;
            std::vector<Rational> h(p.size() + f.size() - 1, Rational(0));
            for (size_t i = 0; i < p.size(); ++i)
                for (size_t j = 0; j < f.size(); ++j) h[i + j] += p[i] * f[j];
            const Rational a(static_cast<int>(g() % 17) - 8, static_cast<int>(1 + g() % 3));
            std::optional<Rational> b;
            if (trial % 3 != 0) b = a + Rational(static_cast<int>(1 + g() % 12), static_cast<int>(1 + g() % 4));
            bool has_zero_poly = true;
            for (const auto& c : h) has_zero_poly = has_zero_poly && c == 0;
            if (has_zero_poly) continue;
            ++cases;
            // The ball version (BallRootFree) runs the same test on balls: it may only claim
            // no root where the exact test does.
            if (choi::BallRootFree(h)(a, b)) {
                ++ball_claimed;
                check(choi::no_root_in(h, a, b), "BallRootFree: claimed no root where the exact test does not");
            }
            if (!choi::no_root_in(h, a, b)) continue;
            ++claimed;
            const RealRoot ra(a);
            for (const RealRoot& x : RealRoot::real_roots(h)) {
                const bool inside = x >= ra && (!b || x <= RealRoot(*b));
                check(!inside, "no_root_in: claimed no root, but exact isolation finds one in the interval");
            }
        }
        check(cases > 500 && claimed > 100, "no_root_in: decides a reasonable share of cases");
        check(ball_claimed > claimed / 2, "BallRootFree: decides most of the cases the exact test does");
        check(choi::BallRootFree({Rational(-5), Rational(1)})(Rational(1), Rational(2)), "BallRootFree: root beyond b");
        check(!choi::BallRootFree({Rational(-2), Rational(1)})(Rational(1), Rational(2)), "BallRootFree: root at b");
        check(!choi::BallRootFree({Rational(-5), Rational(1)})(Rational(1), std::nullopt), "BallRootFree: root beyond a");
        // Roots exactly at the ends are seen; constants have no roots.
        check(!choi::no_root_in({Rational(-1), Rational(1)}, Rational(1), Rational(2)), "no_root_in: root at a");
        check(!choi::no_root_in({Rational(-2), Rational(1)}, Rational(1), Rational(2)), "no_root_in: root at b");
        check(!choi::no_root_in({Rational(-5), Rational(1)}, Rational(1), std::nullopt), "no_root_in: root beyond a");
        check(choi::no_root_in({Rational(-5), Rational(1)}, Rational(1), Rational(2)), "no_root_in: root beyond b");
        check(choi::no_root_in({Rational(3)}, Rational(0), std::nullopt), "no_root_in: a nonzero constant");
        check(choi::no_root_in({Rational(1), Rational(0), Rational(1)}, Rational(0), Rational(5)), "no_root_in: 1 + t^2");
        // Descartes cannot tell on a wide interval: 1 + t^2 on [-5, 5] maps to 26 - 48 s + 26 s^2.
        check(!choi::no_root_in({Rational(1), Rational(0), Rational(1)}, Rational(-5), Rational(5)), "no_root_in: undecided");
    }
    // poly_sign at rational points (issue #160): its double-precision screen must agree with
    // exact rational evaluation, also at exact roots, within 10^-40 of a root, and with
    // coefficients or points outside the range of a double.
    {
        auto exact_sign = [](const std::vector<Rational>& c, const Rational& x) {
            Rational acc = 0;
            for (size_t i = c.size(); i-- > 0;) acc = acc * x + c[i];
            return sgn(acc);
        };
        auto times_linear = [](const std::vector<Rational>& c, const Rational& x) {  // c(t) (t - x)
            std::vector<Rational> out(c.size() + 1, Rational(0));
            for (size_t i = 0; i < c.size(); ++i) {
                out[i + 1] += c[i];
                out[i] -= c[i] * x;
            }
            return out;
        };
        mpz_class big = 1, tiny_den = 1;
        for (int i = 0; i < 40; ++i) tiny_den *= 10;
        for (int i = 0; i < 400; ++i) big *= 10;
        const std::vector<Rational> scales{Rational(1), Rational(1, 1000), Rational(997, 3), Rational(big),
                                           Rational(mpz_class(1), big)};
        int cases = 0;
        for (int trial = 0; trial < 400; ++trial) {
            const Rational scale = scales[static_cast<size_t>(trial) % scales.size()];
            const Rational x = Rational(coef(g), static_cast<int>(1 + g() % 7)) *
                               (trial % 3 == 0 ? scale : Rational(1));
            const int d = 1 + static_cast<int>(g() % 6);
            std::vector<Rational> c(static_cast<size_t>(d + 1));
            for (int i = 0; i <= d; ++i)
                c[static_cast<size_t>(i)] = Rational(coef(g), static_cast<int>(1 + g() % 5)) * (trial % 3 == 1 ? scale : Rational(1));
            if (c.back() == 0) c.back() = 1;
            const RealRoot rx(x);
            check(FieldValue::poly_sign(c, rx) == exact_sign(c, x), "poly_sign at a rational: random polynomial");
            const std::vector<Rational> root = times_linear(c, x);
            check(FieldValue::poly_sign(root, rx) == 0, "poly_sign at a rational: exact root");
            for (int s : {-1, 1}) {
                std::vector<Rational> near = root;
                near[0] += Rational(mpz_class(s), tiny_den);
                check(FieldValue::poly_sign(near, rx) == s, "poly_sign at a rational: 10^-40 from a root");
            }
            ++cases;
        }
        check(cases == 400, "poly_sign at a rational: cases ran");
    }
    // Poly +, - and * (issue #160) against the term-by-term definitions, with integer, rational
    // and mixed coefficients, zero coefficients, cancellation to lower degree, and empty operands.
    {
        using choi::operator*;
        using choi::operator+;
        using choi::operator-;
        auto naive_mul = [](const choi::Poly& a, const choi::Poly& b) {
            if (a.empty() || b.empty()) return choi::Poly{};
            choi::Poly r(a.size() + b.size() - 1, Rational(0));
            for (size_t i = 0; i < a.size(); ++i)
                for (size_t j = 0; j < b.size(); ++j) r[i + j] += a[i] * b[j];
            return choi::trim(r);
        };
        auto naive_add = [](const choi::Poly& a, const choi::Poly& b, int s) {
            choi::Poly r(std::max(a.size(), b.size()), Rational(0));
            for (size_t i = 0; i < a.size(); ++i) r[i] += a[i];
            for (size_t i = 0; i < b.size(); ++i) r[i] += s * b[i];
            return choi::trim(r);
        };
        auto random_poly = [&](int kind) {
            choi::Poly p(static_cast<size_t>(g() % 6));
            for (auto& c : p) {
                const long num = static_cast<long>(g() % 2001) - 1000;
                c = kind == 0 ? Rational(num) : Rational(num, static_cast<long>(1 + g() % (kind == 1 ? 9 : 1000003)));
                c.canonicalize();  // Rational(num, den) does not reduce
                if (g() % 4 == 0) c = 0;
            }
            return choi::trim(p);
        };
        int cases = 0;
        for (int trial = 0; trial < 3000; ++trial) {
            const choi::Poly a = random_poly(trial % 3), b = random_poly((trial / 3) % 3);
            check(a * b == naive_mul(a, b), "Poly *: differs from the term-by-term product");
            check(a + b == naive_add(a, b, 1), "Poly +: differs from the term-by-term sum");
            check(a - b == naive_add(a, b, -1), "Poly -: differs from the term-by-term difference");
            check((a - a).empty(), "Poly -: a - a is not empty");
            for (const auto& c : a * b) check(c.get_den() > 0 && gcd(c.get_num(), c.get_den()) == 1, "Poly *: not canonical");
            ++cases;
        }
        check(cases == 3000, "Poly arithmetic: cases ran");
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
    // quadratic_disc_sign (issue #148) against the rational b^2 - 4ac, with zero, integer,
    // rational and non-canonical negative-denominator coefficients; and nonneg_real_roots on
    // quadratics (zero, double, rational and irrational roots) against real_roots_reference.
    {
        int cases = 0;
        for (int trial = 0; trial < 3000; ++trial) {
            Rational q[3];
            for (auto& x : q) {
                const long num = static_cast<long>(g() % 61) - 30;
                const long den = trial % 3 == 0 ? 1 : static_cast<long>(1 + g() % 12);
                mpz_set_si(x.get_num_mpz_t(), num);
                mpz_set_si(x.get_den_mpz_t(), trial % 5 == 1 ? -den : den);  // not canonicalised
            }
            Rational c0 = q[0], c1 = q[1], c2 = q[2];
            c0.canonicalize();
            c1.canonicalize();
            c2.canonicalize();
            const Rational disc = c1 * c1 - Rational(4) * c0 * c2;
            check(choi::detail::quadratic_disc_sign(q[0], q[1], q[2]) == sgn(disc),
                  "quadratic_disc_sign differs from the rational discriminant");
            if (c2 != 0) {
                const std::vector<Rational> c{c0, c1, c2};
                std::vector<RealRoot> want;
                for (const auto& x : RealRoot::real_roots_reference(c))
                    if (!(x < RealRoot(Rational(0)))) want.push_back(x);
                check(RealRoot::nonneg_real_roots(c) == want, "nonneg_real_roots of a quadratic differs from the reference");
            }
            ++cases;
        }
        check(cases == 3000, "quadratic discriminant: cases ran");
    }
    std::cout << "test_algebraic: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
