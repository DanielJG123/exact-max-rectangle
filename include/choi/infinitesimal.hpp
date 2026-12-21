// Numbers "just after" a rational event angle: rational functions of an infinitesimal
// epsilon > 0, with rational coefficients, ordered by their behaviour as epsilon -> 0+.
//
// The staircase is built at an event angle theta* only where the paper constructs one
// there (the initial staircase at the start of a rotation, S(q) at a ray event, Lemma
// 12). At theta* itself the configuration is degenerate by definition (two vertices are
// aligned), so the staircase "just after" theta* is wanted: t = t* + epsilon. A value is
// N(epsilon)/D(epsilon); its sign is the sign of the lowest nonzero coefficient of N
// times that of D. This is exact, and meets the number requirements of
// choi::staircase (construction from a rational, + - * /, and sgn).
#pragma once

#include "choi/rotation.hpp"

namespace choi {

class Infinitesimal {
   public:
    Infinitesimal() : N_{}, D_{Rational(1)} {}
    Infinitesimal(int k) : Infinitesimal(Rational(k)) {}
    Infinitesimal(const Rational& r) : N_(trim({r})), D_{Rational(1)} {}
    Infinitesimal(Poly N, Poly D) : N_(trim(std::move(N))), D_(trim(std::move(D))) {
        if (D_.empty()) throw std::domain_error("choi: infinitesimal with zero denominator");
        reduce();
    }
    // t* + epsilon.
    static Infinitesimal after(const Rational& t) { return Infinitesimal(Poly{t, Rational(1)}, Poly{Rational(1)}); }
    // p(t* + epsilon) for a polynomial p in t.
    static Poly shift(const Poly& p, const Rational& t) {
        // Taylor coefficients p^(k)(t)/k!.
        Poly out;
        Poly d = p;
        Rational fact = 1;
        for (long k = 0; !d.empty(); ++k) {
            if (k > 0) fact *= k;
            Rational v = 0;
            for (auto it = d.rbegin(); it != d.rend(); ++it) v = v * t + *it;
            out.push_back(v / fact);
            d = derivative(d);
        }
        return trim(out);
    }
    static Infinitesimal at(const Frac& f, const Rational& t) { return Infinitesimal(shift(f.N, t), shift(f.D, t)); }

    friend int sgn(const Infinitesimal& a) { return lowest_sign(a.N_) * lowest_sign(a.D_); }
    friend Infinitesimal operator+(const Infinitesimal& a, const Infinitesimal& b) {
        if (a.D_ == b.D_) return Infinitesimal(a.N_ + b.N_, a.D_);
        return Infinitesimal(a.N_ * b.D_ + b.N_ * a.D_, a.D_ * b.D_);
    }
    friend Infinitesimal operator-(const Infinitesimal& a) { return Infinitesimal(-a.N_, a.D_); }
    friend Infinitesimal operator-(const Infinitesimal& a, const Infinitesimal& b) { return a + (-b); }
    friend Infinitesimal operator*(const Infinitesimal& a, const Infinitesimal& b) {
        return Infinitesimal(a.N_ * b.N_, a.D_ * b.D_);
    }
    friend Infinitesimal operator/(const Infinitesimal& a, const Infinitesimal& b) {
        if (b.N_.empty()) throw std::domain_error("choi: division by zero");
        return Infinitesimal(a.N_ * b.D_, a.D_ * b.N_);
    }
    Infinitesimal& operator+=(const Infinitesimal& b) { return *this = *this + b; }
    Infinitesimal& operator-=(const Infinitesimal& b) { return *this = *this - b; }
    Infinitesimal& operator*=(const Infinitesimal& b) { return *this = *this * b; }
    Infinitesimal& operator/=(const Infinitesimal& b) { return *this = *this / b; }
    friend bool operator<(const Infinitesimal& a, const Infinitesimal& b) { return sgn(a - b) < 0; }
    friend bool operator>(const Infinitesimal& a, const Infinitesimal& b) { return sgn(a - b) > 0; }
    friend bool operator==(const Infinitesimal& a, const Infinitesimal& b) { return sgn(a - b) == 0; }
    // The value at epsilon = 0 (the denominator must not vanish there).
    Rational at_zero() const {
        if (D_.empty() || D_[0] == 0) throw std::domain_error("choi: infinitesimal pole at zero");
        return (N_.empty() ? Rational(0) : N_[0]) / D_[0];
    }

   private:
    static int lowest_sign(const Poly& p) {
        for (const auto& c : p)
            if (c != 0) return sgn(c);
        return 0;
    }
    // Divide N and D by their monic gcd, so N/D is in lowest terms (issue #165). The value
    // is the same element of Q(epsilon), so every sign and comparison is unchanged; without
    // it the degrees and coefficients of N and D multiply at each sum or comparison of values
    // with different denominators: the initial staircase of one top vertex of a traced
    // outline (R11-traced-outline32, a 15-digit t*) took 19 s instead of under a millisecond.
    static void cancel_common_factor(Poly& N, Poly& D) {
        if (N.size() < 2 || D.size() < 2) return;  // a constant shares no factor of positive degree
        fmpq_poly_t n, d, g;
        fmpq_poly_init(n);
        fmpq_poly_init(d);
        fmpq_poly_init(g);
        fmpq_t c;
        fmpq_init(c);
        auto to = [&](fmpq_poly_t out, const Poly& p) {
            for (size_t i = 0; i < p.size(); ++i) {
                detail::to_fmpq(c, p[i]);
                fmpq_poly_set_coeff_fmpq(out, static_cast<slong>(i), c);
            }
        };
        auto from = [&](Poly& out, const fmpq_poly_t p) {
            out.assign(static_cast<size_t>(fmpq_poly_length(p)), Rational(0));
            for (slong i = 0; i < fmpq_poly_length(p); ++i) {
                fmpq_poly_get_coeff_fmpq(c, p, i);
                out[static_cast<size_t>(i)] = detail::from_fmpq(c);
            }
        };
        to(n, N);
        to(d, D);
        fmpq_poly_gcd(g, n, d);
        if (fmpq_poly_degree(g) > 0) {
            fmpq_poly_div(n, n, g);  // exact: g divides both
            fmpq_poly_div(d, d, g);
            from(N, n);
            from(D, d);
        }
        fmpq_clear(c);
        fmpq_poly_clear(g);
        fmpq_poly_clear(d);
        fmpq_poly_clear(n);
    }
    // Put N/D in lowest terms, make D monic-ish (lowest nonzero coefficient 1) and, when D is
    // a monomial, divide it out.
    void reduce() {
        cancel_common_factor(N_, D_);
        size_t k = 0;
        while (D_[k] == 0) ++k;
        size_t j = 0;
        while (j < N_.size() && N_[j] == 0) ++j;
        const size_t common = std::min(k, j == N_.size() ? k : j);
        if (common > 0) {
            N_.erase(N_.begin(), N_.begin() + static_cast<long>(std::min(common, N_.size())));
            D_.erase(D_.begin(), D_.begin() + static_cast<long>(common));
            k -= common;
        }
        const Rational lead = D_[k];
        if (lead != 1) {
            for (auto& c : N_) c /= lead;
            for (auto& c : D_) c /= lead;
        }
    }
    Poly N_, D_;
};

}  // namespace choi
