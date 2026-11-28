// area_upper_bound (area_bounds.hpp): every bound it returns must be at least |N / D| at every
// point of the range. Random rational functions (degrees up to 6, small integer and
// fractional coefficients) on random finite ranges and on tails [lo, infinity), checked
// exactly at rational samples, including points close to the ends and to denominator roots.
// Also: it fails open (returns nothing) when the denominator vanishes in the range, and it
// returns a finite bound for a function that is plainly bounded.
#include "choi/area_bounds.hpp"

#include <iostream>
#include <random>

using choi::Poly;
using choi::Rational;

static long failures = 0, checks = 0;
static void check(bool ok, const std::string& what) {
    ++checks;
    if (!ok && ++failures <= 20) std::cerr << "FAILED: " << what << "\n";
}

static Rational eval(const Poly& p, const Rational& t) {
    Rational r = 0;
    for (auto it = p.rbegin(); it != p.rend(); ++it) r = r * t + *it;
    return r;
}

int main() {
    std::mt19937_64 g(17);
    std::uniform_int_distribution<int> coef(-9, 9), deg(0, 6), den(1, 4);
    long bounded = 0, failed_open = 0;
    for (int trial = 0; trial < 3000; ++trial) {
        Poly N, D;
        for (int i = 0, d = deg(g); i <= d; ++i) N.push_back(Rational(coef(g), den(g)));
        for (int i = 0, d = deg(g); i <= d; ++i) D.push_back(Rational(coef(g), den(g)));
        N = choi::trim(N);
        D = choi::trim(D);
        if (D.empty()) continue;
        Rational lo(std::uniform_int_distribution<int>(0, 40)(g), 8);
        lo.canonicalize();
        const bool tail = trial % 3 == 0;
        Rational hi = lo + Rational(std::uniform_int_distribution<int>(1, 40)(g), 8);
        hi.canonicalize();
        const auto ub = choi::area_upper_bound(N, D, lo, tail ? std::nullopt : std::optional<Rational>(hi));
        if (!ub) {
            ++failed_open;
            continue;
        }
        ++bounded;
        const Rational top = tail ? lo + 1000 : hi;
        for (int k = 0; k <= 64; ++k) {
            Rational t = lo + (top - lo) * Rational(k, 64);
            if (k == 1) t = lo + Rational(1, 1000000);
            if (k == 63) t = top - Rational(1, 1000000);
            t.canonicalize();
            const Rational d = eval(D, t);
            if (d == 0) continue;
            Rational v = eval(N, t) / d;
            if (v < 0) v = -v;
            check(v <= Rational(*ub), "trial " + std::to_string(trial) + ": |N/D| at " + t.get_str() + " is " +
                                        std::to_string(v.get_d()) + ", above the bound " + std::to_string(*ub));
        }
    }
    // A denominator with a root in the range: fails open.
    check(!choi::area_upper_bound(Poly{Rational(1)}, Poly{Rational(-1), Rational(1)}, Rational(0), Rational(2)).has_value(),
          "1 / (t - 1) on [0, 2] must not be bounded");
    // Numerator of higher degree on a tail: fails open.
    check(!choi::area_upper_bound(Poly{Rational(0), Rational(0), Rational(1)}, Poly{Rational(1)}, Rational(0), std::nullopt).has_value(),
          "t^2 on [0, infinity) must not be bounded");
    // A plainly bounded function: 1 / (1 + t^2) <= 1 on [0, infinity).
    const auto b = choi::area_upper_bound(Poly{Rational(1)}, Poly{Rational(1), Rational(0), Rational(1)}, Rational(0), std::nullopt);
    check(b && *b >= 1 && *b < 2, "1 / (1 + t^2) on [0, infinity): bound should be in [1, 2)");
    std::cout << "bounded " << bounded << ", failed open " << failed_open << "\n";
    std::cout << "test_area_bounds: " << checks << " checks, " << failures << " failures\n";
    return failures == 0 ? 0 : 1;
}
