// Exact real algebraic numbers on FLINT.
//
// RealRoot: a real algebraic number (FLINT qqbar: minimal polynomial and an enclosure),
//   with exact comparison. Event angles of the rotating sweep are such roots of the
//   tan-substituted event equations.
// FieldValue: an element of Q(r) for one real root r, kept as a rational polynomial
//   reduced modulo r's minimal polynomial. Ring operations are exact polynomial
//   arithmetic; the sign of a nonzero element is found by evaluating it on ever finer
//   ball enclosures of r (it cannot be zero: the minimal polynomial is irreducible and
//   the reduced polynomial has lower degree). This avoids qqbar arithmetic, which
//   recomputes minimal polynomials and is expensive. Values over different roots are
//   compared through qqbar, which is exact but slower, and only needed across events.
//
// FieldValue meets the number requirements of prs::MeshWalker (construction from a
// rational, +, -, *, unary -, and sgn), so rays can be shot at algebraic angles.
#pragma once

#include <flint/arb.h>
#include <flint/arb_fmpz_poly.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/qqbar.h>
#include <gmpxx.h>

#include <algorithm>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <utility>
#include <vector>

namespace choi {

// Rationals are GMP's mpq_class. GMP requires canonical values (a reduced fraction, positive
// denominator); mpq_class(a, b) does not reduce, so values built that way must be
// canonicalize()d. The conversion to FLINT below canonicalises, so a non-canonical value
// passed to this library's wrappers is still read correctly (review #12).
using Rational = mpq_class;

namespace detail {
inline void to_fmpq(fmpq_t out, const Rational& q) {
    fmpq_set_mpq(out, q.get_mpq_t());
    fmpq_canonicalise(out);
}
inline Rational from_fmpq(const fmpq_t q) {
    Rational r;
    fmpq_get_mpq(r.get_mpq_t(), q);
    return r;
}
}  // namespace detail

class RealRoot {
   public:
    RealRoot() { qqbar_init(x_); }
    explicit RealRoot(const Rational& q) {
        qqbar_init(x_);
        fmpq_t f;
        fmpq_init(f);
        detail::to_fmpq(f, q);
        qqbar_set_fmpq(x_, f);
        fmpq_clear(f);
    }
    RealRoot(const RealRoot& o) {
        qqbar_init(x_);
        qqbar_set(x_, o.x_);
    }
    RealRoot(RealRoot&& o) noexcept {
        qqbar_init(x_);
        qqbar_swap(x_, o.x_);
    }
    RealRoot& operator=(RealRoot o) noexcept {
        qqbar_swap(x_, o.x_);
        return *this;
    }
    ~RealRoot() { qqbar_clear(x_); }

    // Distinct real roots of the polynomial with rational coefficients c[0] + c[1] x + ...,
    // in increasing order. The polynomial must be nonzero.
    static std::vector<RealRoot> real_roots(const std::vector<Rational>& c) {
        fmpq_poly_t q;
        fmpq_poly_init(q);
        fmpq_t f;
        fmpq_init(f);
        for (size_t i = 0; i < c.size(); ++i) {
            detail::to_fmpq(f, c[i]);
            fmpq_poly_set_coeff_fmpq(q, static_cast<slong>(i), f);
        }
        fmpq_clear(f);
        if (fmpq_poly_is_zero(q)) {
            fmpq_poly_clear(q);
            throw std::invalid_argument("choi: roots of the zero polynomial");
        }
        fmpz_poly_t z;
        fmpz_poly_init(z);
        fmpq_poly_get_numerator(z, q);
        fmpq_poly_clear(q);
        // Same roots for the primitive part with a positive leading coefficient: the key of
        // the memo below. The same polynomials recur across determining sets and events.
        fmpz_poly_primitive_part(z, z);
        if (fmpz_sgn(fmpz_poly_lead(z)) < 0) fmpz_poly_neg(z, z);
        std::vector<mpz_class> key(static_cast<size_t>(fmpz_poly_length(z)));
        for (slong i = 0; i < fmpz_poly_length(z); ++i) fmpz_get_mpz(key[static_cast<size_t>(i)].get_mpz_t(), z->coeffs + i);
        {
            // The memo is shared by all threads (parallel.hpp). Only a pointer is copied under
            // the lock; the roots are copied, or computed, outside it, and a duplicate insert by
            // another thread is harmless.
            std::shared_ptr<const std::vector<RealRoot>> hit;
            {
                const std::lock_guard<std::mutex> lock(roots_memo_mutex());
                auto& memo = roots_memo();
                if (auto it = memo.find(key); it != memo.end()) hit = it->second;
            }
            if (hit) {
                fmpz_poly_clear(z);
                return *hit;
            }
        }
        auto remember = [&key](const std::vector<RealRoot>& roots) {
            auto shared = std::make_shared<const std::vector<RealRoot>>(roots);
            const std::lock_guard<std::mutex> lock(roots_memo_mutex());
            auto& memo = roots_memo();
            if (memo.size() >= 200000) memo.clear();
            memo.emplace(std::move(key), std::move(shared));
        };
        std::vector<RealRoot> out;
        const slong d = fmpz_poly_degree(z);
        if (d == 1) {  // a z1 x + z0: the rational root -z0 / z1, without qqbar root finding
            fmpq_t r;
            fmpq_init(r);
            fmpz_neg(fmpq_numref(r), z->coeffs + 0);
            fmpz_set(fmpq_denref(r), z->coeffs + 1);
            fmpq_canonicalise(r);
            RealRoot x;
            qqbar_set_fmpq(x.x_, r);
            fmpq_clear(r);
            fmpz_poly_clear(z);
            out.push_back(std::move(x));
            remember(out);
            return out;
        }
        if (d > 0) {
            qqbar_ptr r = _qqbar_vec_init(d);
            qqbar_roots_fmpz_poly(r, z, 0);
            for (slong i = 0; i < d; ++i) {
                if (!qqbar_is_real(r + i)) continue;
                RealRoot x;
                qqbar_set(x.x_, r + i);
                out.push_back(std::move(x));
            }
            _qqbar_vec_clear(r, d);
        }
        fmpz_poly_clear(z);
        std::sort(out.begin(), out.end());
        out.erase(std::unique(out.begin(), out.end()), out.end());
        remember(out);
        return out;
    }

    int degree() const { return static_cast<int>(qqbar_degree(x_)); }
    bool is_rational() const { return degree() == 1; }
    Rational rational_value() const {
        if (!is_rational()) throw std::logic_error("choi: root is irrational");
        fmpq_t f;
        fmpq_init(f);
        qqbar_get_fmpq(f, x_);
        Rational r = detail::from_fmpq(f);
        fmpq_clear(f);
        return r;
    }
    double approx() const {
        arb_t a;
        arb_init(a);
        qqbar_get_arb(a, x_, 64);
        const double d = arf_get_d(arb_midref(a), ARF_RND_NEAR);
        arb_clear(a);
        return d;
    }
    // Enclosure of the root at `prec` bits.
    void enclosure(arb_t out, slong prec) const { qqbar_get_arb(out, x_, prec); }
    const qqbar_struct* raw() const { return x_; }
    qqbar_struct* raw() { return x_; }

    friend int compare(const RealRoot& a, const RealRoot& b) { return qqbar_cmp_re(a.x_, b.x_); }
    friend bool operator<(const RealRoot& a, const RealRoot& b) { return compare(a, b) < 0; }
    friend bool operator>(const RealRoot& a, const RealRoot& b) { return compare(a, b) > 0; }
    friend bool operator<=(const RealRoot& a, const RealRoot& b) { return compare(a, b) <= 0; }
    friend bool operator>=(const RealRoot& a, const RealRoot& b) { return compare(a, b) >= 0; }
    friend bool operator==(const RealRoot& a, const RealRoot& b) { return qqbar_equal(a.x_, b.x_); }
    friend bool operator!=(const RealRoot& a, const RealRoot& b) { return !qqbar_equal(a.x_, b.x_); }

   private:
    static std::map<std::vector<mpz_class>, std::shared_ptr<const std::vector<RealRoot>>>& roots_memo() {
        static std::map<std::vector<mpz_class>, std::shared_ptr<const std::vector<RealRoot>>> m;
        return m;
    }
    static std::mutex& roots_memo_mutex() {
        static std::mutex m;
        return m;
    }
    qqbar_t x_;
};

// An exact rational strictly above (or below) the root: the upper (lower) end of a ball
// enclosure, plus (minus) one. Exact for any magnitude, with no conversion through a machine
// integer or a double (review #12: large tangents near a chart join).
inline Rational rational_strictly_above(const RealRoot& x) {
    arb_t a;
    arb_init(a);
    x.enclosure(a, 64);
    arf_t u;
    arf_init(u);
    arb_get_ubound_arf(u, a, 64);
    fmpq_t q;
    fmpq_init(q);
    arf_get_fmpq(q, u);
    const Rational r = detail::from_fmpq(q) + 1;
    fmpq_clear(q);
    arf_clear(u);
    arb_clear(a);
    return r;
}
inline Rational rational_strictly_below(const RealRoot& x) {
    arb_t a;
    arb_init(a);
    x.enclosure(a, 64);
    arf_t l;
    arf_init(l);
    arb_get_lbound_arf(l, a, 64);
    fmpq_t q;
    fmpq_init(q);
    arf_get_fmpq(q, l);
    const Rational r = detail::from_fmpq(q) - 1;
    fmpq_clear(q);
    arf_clear(l);
    arb_clear(a);
    return r;
}

// A rational strictly between two real roots a < b (from ball enclosures, then checked exactly).
inline Rational rational_between(const RealRoot& a, const RealRoot& b) {
    if (!(a < b)) throw std::invalid_argument("choi: rational_between needs a < b");
    arb_t x, y;
    arb_init(x);
    arb_init(y);
    arf_t hi, lo, mid;
    arf_init(hi);
    arf_init(lo);
    arf_init(mid);
    fmpq_t q;
    fmpq_init(q);
    Rational r;
    for (slong prec = 64;; prec *= 2) {
        a.enclosure(x, prec);
        b.enclosure(y, prec);
        arb_get_ubound_arf(hi, x, prec);
        arb_get_lbound_arf(lo, y, prec);
        if (arf_cmp(hi, lo) < 0) {
            arf_add(mid, hi, lo, ARF_PREC_EXACT, ARF_RND_DOWN);
            arf_mul_2exp_si(mid, mid, -1);
            arf_get_fmpq(q, mid);
            r = detail::from_fmpq(q);
            if (RealRoot(r) > a && RealRoot(r) < b) break;
        }
        if (prec > (1L << 20)) throw std::runtime_error("choi: roots not separated");
    }
    fmpq_clear(q);
    arf_clear(hi);
    arf_clear(lo);
    arf_clear(mid);
    arb_clear(x);
    arb_clear(y);
    return r;
}

class FieldValue {
   public:
    FieldValue() { fmpq_poly_init(v_); }
    FieldValue(int k) : FieldValue(Rational(k)) {}
    FieldValue(const Rational& q) {
        fmpq_poly_init(v_);
        fmpq_t f;
        fmpq_init(f);
        detail::to_fmpq(f, q);
        fmpq_poly_set_fmpq(v_, f);
        fmpq_clear(f);
    }
    FieldValue(const FieldValue& o) : K_(o.K_) {
        fmpq_poly_init(v_);
        fmpq_poly_set(v_, o.v_);
    }
    FieldValue(FieldValue&& o) noexcept : K_(std::move(o.K_)) {
        fmpq_poly_init(v_);
        fmpq_poly_swap(v_, o.v_);
    }
    FieldValue& operator=(FieldValue o) noexcept {
        K_ = std::move(o.K_);
        fmpq_poly_swap(v_, o.v_);
        return *this;
    }
    ~FieldValue() { fmpq_poly_clear(v_); }

    // The root r itself, as an element of Q(r).
    static FieldValue generator(const RealRoot& r) {
        if (r.is_rational()) return FieldValue(r.rational_value());
        FieldValue g;
        g.K_ = std::make_shared<Field>(r);
        fmpq_poly_set_coeff_si(g.v_, 1, 1);
        return g;
    }
    // p(r) for the polynomial c[0] + c[1] r + ... .
    // The result is the remainder of c modulo r's minimal polynomial, as the earlier Horner
    // scheme (a reduction after every multiplication) gave: the remainder is unique.
    static FieldValue polynomial(const std::vector<Rational>& c, const RealRoot& r) {
        if (r.is_rational()) {
            const Rational x = r.rational_value();
            Rational acc = 0;
            for (auto it = c.rbegin(); it != c.rend(); ++it) acc = acc * x + *it;
            return FieldValue(acc);
        }
        FieldValue out = generator(r);
        fmpq_poly_zero(out.v_);
        fmpq_t f;
        fmpq_init(f);
        for (size_t i = 0; i < c.size(); ++i) {
            detail::to_fmpq(f, c[i]);
            fmpq_poly_set_coeff_fmpq(out.v_, static_cast<slong>(i), f);
        }
        fmpq_clear(f);
        fmpq_poly_rem(out.v_, out.v_, out.K_->modulus);
        return out;
    }
    bool is_rational() const { return !K_ || fmpq_poly_degree(v_) <= 0; }
    Rational rational_value() const {
        if (!is_rational()) throw std::logic_error("choi: value is irrational");
        fmpq_t f;
        fmpq_init(f);
        fmpq_poly_get_coeff_fmpq(f, v_, 0);
        Rational r = detail::from_fmpq(f);
        fmpq_clear(f);
        return r;
    }

    friend int sgn(const FieldValue& a) {
        if (fmpq_poly_is_zero(a.v_)) return 0;
        if (a.is_rational()) return sgn(a.rational_value());
        // Nonzero element of Q(r): refine until the enclosure excludes 0.
        fmpz_poly_t num;
        fmpz_poly_init(num);
        fmpq_poly_get_numerator(num, a.v_);  // the denominator is positive
        arb_t x, y;
        arb_init(x);
        arb_init(y);
        int s = 0;
        for (slong prec = 64; prec <= (1L << 20) && s == 0; prec *= 2) {
            a.K_->root.enclosure(x, prec);
            arb_fmpz_poly_evaluate_arb(y, num, x, prec);
            if (arb_is_positive(y)) s = 1;
            else if (arb_is_negative(y)) s = -1;
        }
        arb_clear(x);
        arb_clear(y);
        fmpz_poly_clear(num);
        if (s == 0) throw std::runtime_error("choi: sign of a nonzero algebraic value not resolved");
        return s;
    }

    // The value as a real algebraic number (exact; slower than sgn).
    RealRoot to_root() const {
        if (is_rational()) return RealRoot(rational_value());
        RealRoot out;
        qqbar_evaluate_fmpq_poly(out.raw(), v_, K_->root.raw());
        return out;
    }
    // Exact comparison, also between values over different roots.
    friend int compare(const FieldValue& a, const FieldValue& b) {
        if (compatible(a, b)) return sgn(a - b);
        return compare(a.to_root(), b.to_root());
    }
    double approx() const {
        if (is_rational()) return rational_value().get_d();
        return to_root().approx();
    }
    // Exactly whether this value is greater than b (exceeds) or smaller than b (below).
    // Filtered: ball enclosures of both at 64 bits decide it unless they overlap; only then
    // is the value built as a qqbar (to_root, the expensive step) and compared exactly.
    bool exceeds(const RealRoot& b) const { return compare_filtered(b) > 0; }
    bool below(const RealRoot& b) const { return compare_filtered(b) < 0; }
    int compare_filtered(const RealRoot& b) const {
        if (is_rational()) return compare(RealRoot(rational_value()), b);
        arb_t x, y, v;
        arb_init(x);
        arb_init(y);
        arb_init(v);
        const slong prec = 64;
        K_->root.enclosure(x, prec);
        fmpz_poly_t num;
        fmpz_poly_init(num);
        fmpq_poly_get_numerator(num, v_);
        arb_fmpz_poly_evaluate_arb(v, num, x, prec);
        arb_div_fmpz(v, v, fmpq_poly_denref(v_), prec);  // v_ = num / den, den > 0
        fmpz_poly_clear(num);
        b.enclosure(y, prec);
        int decided = 0;  // 1: greater, -1: smaller, 0: the balls overlap
        if (arb_gt(v, y)) decided = 1;
        else if (arb_lt(v, y)) decided = -1;
        arb_clear(x);
        arb_clear(y);
        arb_clear(v);
        if (decided != 0) return decided;
        return compare(to_root(), b);
    }

    friend FieldValue operator+(const FieldValue& a, const FieldValue& b) {
        FieldValue r;
        r.K_ = common(a, b);
        fmpq_poly_add(r.v_, a.v_, b.v_);
        return r;
    }
    friend FieldValue operator-(const FieldValue& a, const FieldValue& b) {
        FieldValue r;
        r.K_ = common(a, b);
        fmpq_poly_sub(r.v_, a.v_, b.v_);
        return r;
    }
    friend FieldValue operator*(const FieldValue& a, const FieldValue& b) {
        FieldValue r;
        r.K_ = common(a, b);
        fmpq_poly_mul(r.v_, a.v_, b.v_);
        if (r.K_) fmpq_poly_rem(r.v_, r.v_, r.K_->modulus);
        return r;
    }
    // Division by a nonzero value: b is inverted modulo the minimal polynomial (extended gcd).
    friend FieldValue operator/(const FieldValue& a, const FieldValue& b) {
        if (fmpq_poly_is_zero(b.v_)) throw std::domain_error("choi: division by zero");
        FieldValue inv;
        inv.K_ = b.K_;
        if (b.is_rational() || !b.K_) {
            fmpq_poly_inv(inv.v_, b.v_);  // constant
        } else {
            fmpq_poly_t g, s;
            fmpq_poly_init(g);
            fmpq_poly_init(s);
            fmpq_poly_xgcd(g, inv.v_, s, b.v_, b.K_->modulus);  // g = 1 = inv*b + s*m
            fmpq_poly_clear(g);
            fmpq_poly_clear(s);
        }
        return a * inv;
    }
    FieldValue& operator/=(const FieldValue& b) { return *this = *this / b; }
    friend FieldValue operator-(const FieldValue& a) {
        FieldValue r;
        r.K_ = a.K_;
        fmpq_poly_neg(r.v_, a.v_);
        return r;
    }
    FieldValue& operator+=(const FieldValue& b) { return *this = *this + b; }
    FieldValue& operator-=(const FieldValue& b) { return *this = *this - b; }
    FieldValue& operator*=(const FieldValue& b) { return *this = *this * b; }
    friend bool operator<(const FieldValue& a, const FieldValue& b) { return compare(a, b) < 0; }
    friend bool operator>(const FieldValue& a, const FieldValue& b) { return compare(a, b) > 0; }
    friend bool operator<=(const FieldValue& a, const FieldValue& b) { return compare(a, b) <= 0; }
    friend bool operator>=(const FieldValue& a, const FieldValue& b) { return compare(a, b) >= 0; }
    friend bool operator==(const FieldValue& a, const FieldValue& b) { return compare(a, b) == 0; }
    friend bool operator!=(const FieldValue& a, const FieldValue& b) { return compare(a, b) != 0; }

   private:
    struct Field {
        RealRoot root;
        fmpq_poly_t modulus;  // minimal polynomial of root
        explicit Field(const RealRoot& r) : root(r) {
            fmpq_poly_init(modulus);
            fmpq_poly_set_fmpz_poly(modulus, QQBAR_POLY(root.raw()));
        }
        ~Field() { fmpq_poly_clear(modulus); }
        Field(const Field&) = delete;
        Field& operator=(const Field&) = delete;
    };
    static bool same_field(const std::shared_ptr<Field>& a, const std::shared_ptr<Field>& b) {
        return a == b || (a && b && a->root == b->root);
    }
    // Both values lie in a common field (one may be rational).
    static bool compatible(const FieldValue& a, const FieldValue& b) {
        return a.is_rational() || b.is_rational() || same_field(a.K_, b.K_);
    }
    static std::shared_ptr<Field> common(const FieldValue& a, const FieldValue& b) {
        if (a.is_rational()) return b.K_ ? b.K_ : a.K_;
        if (b.is_rational()) return a.K_;
        if (!same_field(a.K_, b.K_)) throw std::logic_error("choi: arithmetic between different algebraic fields");
        return a.K_;
    }

    std::shared_ptr<Field> K_;
    fmpq_poly_t v_;
};

}  // namespace choi
