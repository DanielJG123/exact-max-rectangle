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
//
// FLINT version notes: requires FLINT >= 3.0 (verified on FLINT 3.0.1 through 3.6.0).
// RealRoot::real_roots_impl uses FLINT's underscore API `_fmpz_poly_num_real_roots_sturm`
// (and computes squarefree parts via `z / gcd(z, z')` rather than FLINT 3.1+'s
// `fmpz_poly_squarefree_part`). Keep an eye on `_fmpz_poly_num_real_roots_sturm` across
// upstream FLINT upgrades.
#pragma once

#include <flint/arb.h>
#include <flint/arb_fmpz_poly.h>
#include <flint/flint.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/qqbar.h>
#include <gmpxx.h>

#include "choi/root_profile.hpp"

#include <algorithm>
#include <array>
#include <cmath>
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
// Sign of b^2 - 4 a c for rationals a = an/ad, b = bn/bd, c = cn/cd, by integer products only
// (issue #148): b^2 - 4ac = (bn^2 ad cd - 4 an cn bd^2) / (bd^2 ad cd), and bd^2 > 0. The
// rational expression reduced each of its products and the difference by gcds.
inline int quadratic_disc_sign(const Rational& a, const Rational& b, const Rational& c) {
    mpz_class lhs, rhs;
    mpz_mul(lhs.get_mpz_t(), b.get_num_mpz_t(), b.get_num_mpz_t());
    mpz_mul(lhs.get_mpz_t(), lhs.get_mpz_t(), a.get_den_mpz_t());
    mpz_mul(lhs.get_mpz_t(), lhs.get_mpz_t(), c.get_den_mpz_t());
    mpz_mul(rhs.get_mpz_t(), a.get_num_mpz_t(), c.get_num_mpz_t());
    mpz_mul(rhs.get_mpz_t(), rhs.get_mpz_t(), b.get_den_mpz_t());
    mpz_mul(rhs.get_mpz_t(), rhs.get_mpz_t(), b.get_den_mpz_t());
    mpz_mul_2exp(rhs.get_mpz_t(), rhs.get_mpz_t(), 2);
    const int s = mpz_cmp(lhs.get_mpz_t(), rhs.get_mpz_t());
    const int sign = s > 0 ? 1 : s < 0 ? -1 : 0;
    return sign * mpz_sgn(a.get_den_mpz_t()) * mpz_sgn(c.get_den_mpz_t());
}
inline void to_fmpq(fmpq_t out, const Rational& q) {
    fmpq_set_mpq(out, q.get_mpq_t());
    fmpq_canonicalise(out);
}
inline Rational from_fmpq(const fmpq_t q) {
    Rational r;
    fmpq_get_mpq(r.get_mpq_t(), q);
    return r;
}
// z = L c, with L > 0 the lcm of the denominators of c: an integer polynomial with the same
// roots as c, in one pass (issue #160). Exact for non-canonical inputs too: each den divides
// L, so num * (L / den) = L * num / den.
inline void load_scaled_fmpz_poly(fmpz_poly_t z, const std::vector<Rational>& c) {
    mpz_class L(1), m;
    bool integral = true;  // every denominator exactly 1 (a non-canonical -1 has L = 1 too)
    for (const auto& x : c)
        if (mpz_cmp_ui(x.get_den_mpz_t(), 1) != 0) {
            integral = false;
            mpz_lcm(L.get_mpz_t(), L.get_mpz_t(), x.get_den_mpz_t());
        }
    const slong n = static_cast<slong>(c.size());
    fmpz_poly_fit_length(z, n);
    for (slong i = 0; i < n; ++i) {
        const Rational& x = c[static_cast<size_t>(i)];
        if (integral) {
            fmpz_set_mpz(z->coeffs + i, x.get_num_mpz_t());
        } else {
            mpz_divexact(m.get_mpz_t(), L.get_mpz_t(), x.get_den_mpz_t());
            mpz_mul(m.get_mpz_t(), m.get_mpz_t(), x.get_num_mpz_t());
            fmpz_set_mpz(z->coeffs + i, m.get_mpz_t());
        }
    }
    for (slong i = n; i < z->length; ++i) fmpz_zero(z->coeffs + i);
    _fmpz_poly_set_length(z, n);
    _fmpz_poly_normalise(z);
}
// out = c as a canonical fmpq_poly: L c over L, canonicalised once. Setting coefficient by
// coefficient (fmpq_poly_set_coeff_fmpq) re-canonicalised the whole polynomial at each one.
inline void load_fmpq_poly(fmpq_poly_t out, const std::vector<Rational>& c) {
    mpz_class L(1), m;
    bool integral = true;  // every denominator exactly 1 (a non-canonical -1 has L = 1 too)
    for (const auto& x : c)
        if (mpz_cmp_ui(x.get_den_mpz_t(), 1) != 0) {
            integral = false;
            mpz_lcm(L.get_mpz_t(), L.get_mpz_t(), x.get_den_mpz_t());
        }
    const slong n = static_cast<slong>(c.size());
    fmpq_poly_zero(out);
    fmpq_poly_fit_length(out, n);
    for (slong i = 0; i < n; ++i) {
        const Rational& x = c[static_cast<size_t>(i)];
        if (integral) {
            fmpz_set_mpz(out->coeffs + i, x.get_num_mpz_t());
        } else {
            mpz_divexact(m.get_mpz_t(), L.get_mpz_t(), x.get_den_mpz_t());
            mpz_mul(m.get_mpz_t(), m.get_mpz_t(), x.get_num_mpz_t());
            fmpz_set_mpz(out->coeffs + i, m.get_mpz_t());
        }
    }
    fmpz_set_mpz(out->den, L.get_mpz_t());
    _fmpq_poly_set_length(out, n);
    _fmpq_poly_normalise(out);
    fmpq_poly_canonicalise(out);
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
        return real_roots_impl(c, false);
    }

    // Reference implementation (unfiltered qqbar_roots_fmpz_poly on the primitive integer
    // polynomial, filtering real roots and sorting) kept for differential testing of
    // real_roots() / nonneg_real_roots() (issue #102).
    static std::vector<RealRoot> real_roots_reference(const std::vector<Rational>& c) {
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
        fmpz_poly_primitive_part(z, z);
        if (fmpz_sgn(fmpz_poly_lead(z)) < 0) fmpz_poly_neg(z, z);
        const slong d = fmpz_poly_degree(z);
        std::vector<RealRoot> out;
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
            std::sort(out.begin(), out.end());
            out.erase(std::unique(out.begin(), out.end()), out.end());
        }
        fmpz_poly_clear(z);
        return out;
    }

    // Distinct nonnegative (x >= 0) real roots of c[0] + c[1] x + ..., in increasing order.
    // Uses Descartes' sign rule and Sturm positive-root counts to skip polynomials and
    // irreducible factors with no nonnegative real roots without computing complex roots.
    static std::vector<RealRoot> nonneg_real_roots(const std::vector<Rational>& c) {
        // Fast O(d) pre-filters before touching FLINT or the shared roots memo.
        size_t len = c.size();
        while (len > 0 && c[len - 1] == 0) --len;
        if (len == 0) throw std::invalid_argument("choi: roots of the zero polynomial");
        if (len <= 2) CHOI_RP_BUMP(NonnegPrefilter);
        if (len == 1) return {};
        if (len == 2) {
            const Rational r = -c[0] / c[1];
            if (r < 0) return {};
            return {RealRoot(r)};
        }
        // Descartes' rule of signs: if c[0] != 0 and all nonzero coefficients share a sign,
        // there are zero roots in [0, +infinity).
        if (c[0] != 0) {
            const int s0 = sgn(c[0]);
            bool same_sign = true;
            for (size_t i = 1; i < len; ++i) {
                const int si = sgn(c[i]);
                if (si != 0 && si != s0) {
                    same_sign = false;
                    break;
                }
            }
            if (same_sign) {
                CHOI_RP_BUMP(NonnegPrefilter);
                return {};
            }
        }
        if (len == 3) {
            const int ds = detail::quadratic_disc_sign(c[0], c[1], c[2]);
            if (ds <= 0) CHOI_RP_BUMP(NonnegPrefilter);
            if (ds < 0) return {};
            if (ds == 0) {
                const Rational r = -c[1] / (Rational(2) * c[2]);
                if (r < 0) return {};
                return {RealRoot(r)};
            }
        }
        return real_roots_impl(c, true);
    }

   private:
    // p(i) = 0: the alternating sums of the even and of the odd coefficients both vanish.
    static bool divisible_by_t2_plus_1(const fmpz_poly_t p) {
        const slong len = fmpz_poly_length(p);
        fmpz_t re, im;
        fmpz_init(re);
        fmpz_init(im);
        for (slong k = 0; k < len; ++k) {
            fmpz* acc = (k % 2 == 0) ? re : im;
            if ((k / 2) % 2 == 0) fmpz_add(acc, acc, p->coeffs + k);
            else fmpz_sub(acc, acc, p->coeffs + k);
        }
        const bool divisible = fmpz_is_zero(re) && fmpz_is_zero(im);
        fmpz_clear(re);
        fmpz_clear(im);
        return divisible;
    }
    static bool poly_has_same_sign_coeffs(const fmpz_poly_t p) {
        const slong len = fmpz_poly_length(p);
        if (len <= 0 || fmpz_is_zero(p->coeffs + 0)) return false;
        const int s0 = fmpz_sgn(p->coeffs + 0);
        for (slong i = 1; i < len; ++i) {
            const int si = fmpz_sgn(p->coeffs + i);
            if (si != 0 && si != s0) return false;
        }
        return true;
    }

    static void append_quad_roots(const fmpz_poly_t f, bool nonneg_only, std::vector<RealRoot>& out) {
        // f(x) = c0 + c1*x + c2*x^2 with c2 > 0 (primitive irreducible or degree-2 poly).
        fmpz_t disc, tmp;
        fmpz_init(disc);
        fmpz_init(tmp);
        fmpz_mul(disc, f->coeffs + 1, f->coeffs + 1);
        fmpz_mul(tmp, f->coeffs + 0, f->coeffs + 2);
        fmpz_mul_2exp(tmp, tmp, 2);
        fmpz_sub(disc, disc, tmp);
        const int sd = fmpz_sgn(disc);
        if (sd < 0) {
            CHOI_RP_BUMP(QuadNegDisc);
            fmpz_clear(disc);
            fmpz_clear(tmp);
            return;
        }
        if (sd == 0) {
            CHOI_RP_BUMP(QuadZeroDisc);
            fmpq_t r;
            fmpq_init(r);
            fmpz_neg(fmpq_numref(r), f->coeffs + 1);
            fmpz_mul_2exp(fmpq_denref(r), f->coeffs + 2, 1);
            fmpq_canonicalise(r);
            if (!nonneg_only || fmpq_sgn(r) >= 0) {
                RealRoot x;
                qqbar_set_fmpq(x.x_, r);
                out.push_back(std::move(x));
            }
            fmpq_clear(r);
            fmpz_clear(disc);
            fmpz_clear(tmp);
            return;
        }
        if (fmpz_is_square(disc)) {
            CHOI_RP_BUMP(QuadSquareDisc);
            fmpz_sqrt(tmp, disc);
            fmpz_t den;
            fmpz_init(den);
            fmpz_mul_2exp(den, f->coeffs + 2, 1);
            fmpq_t r;
            fmpq_init(r);
            for (int sign : {-1, 1}) {
                fmpz_neg(fmpq_numref(r), f->coeffs + 1);
                if (sign < 0) fmpz_sub(fmpq_numref(r), fmpq_numref(r), tmp);
                else fmpz_add(fmpq_numref(r), fmpq_numref(r), tmp);
                fmpz_set(fmpq_denref(r), den);
                fmpq_canonicalise(r);
                if (!nonneg_only || fmpq_sgn(r) >= 0) {
                    RealRoot x;
                    qqbar_set_fmpq(x.x_, r);
                    out.push_back(std::move(x));
                }
            }
            fmpq_clear(r);
            fmpz_clear(den);
            fmpz_clear(disc);
            fmpz_clear(tmp);
            return;
        }
        fmpz_clear(tmp);
        if (nonneg_only && poly_has_same_sign_coeffs(f)) {
            fmpz_clear(disc);
            return;
        }
        CHOI_RP_SCOPE(QuadIrrational);
        append_irrational_quad_roots(f, disc, nonneg_only, out);
        fmpz_clear(disc);
    }

    // The two roots (-c1 -+ sqrt(disc)) / (2 c2) of f = c0 + c1 x + c2 x^2: primitive, c2 > 0,
    // disc = c1^2 - 4 c0 c2 > 0 and not a square, so f is irreducible and is the minimal
    // polynomial of both roots, which are real, irrational and nonzero. A qqbar is its minimal
    // polynomial and a complex ball isolating it among that polynomial's roots, so each root is
    // built directly from the quadratic formula in Arb (issue #148): two disjoint real balls,
    // each excluding 0, with imaginary part exactly 0 as qqbar_roots_fmpz_poly gives real roots.
    // The general complex root isolation of qqbar_roots_fmpz_poly is not needed.
    static void append_irrational_quad_roots(const fmpz_poly_t f, const fmpz_t disc, bool nonneg_only,
                                             std::vector<RealRoot>& out) {
        arb_t s, den, lo, hi;
        arb_init(s);
        arb_init(den);
        arb_init(lo);
        arb_init(hi);
        for (slong prec = 64;; prec *= 2) {
            arb_sqrt_fmpz(s, disc, prec);
            arb_set_fmpz(den, f->coeffs + 2);
            arb_mul_2exp_si(den, den, 1);
            arb_set_fmpz(lo, f->coeffs + 1);
            arb_neg(lo, lo);
            arb_add(hi, lo, s, prec);
            arb_sub(lo, lo, s, prec);
            arb_div(lo, lo, den, prec);
            arb_div(hi, hi, den, prec);
            if (!arb_overlaps(lo, hi) && !arb_contains_zero(lo) && !arb_contains_zero(hi)) break;
            if (prec > (1L << 20)) {
                arb_clear(s);
                arb_clear(den);
                arb_clear(lo);
                arb_clear(hi);
                throw std::runtime_error("choi: quadratic roots not separated");
            }
        }
        for (arb_srcptr b : {static_cast<arb_srcptr>(lo), static_cast<arb_srcptr>(hi)}) {
            if (nonneg_only && arb_is_negative(b)) continue;
            RealRoot x;
            fmpz_poly_set(QQBAR_POLY(x.x_), f);
            // The minimal polynomial has a positive leading coefficient (f has one from every
            // caller; normalised here so a negative one cannot make an invalid qqbar).
            if (fmpz_sgn(fmpz_poly_lead(QQBAR_POLY(x.x_))) < 0) fmpz_poly_neg(QQBAR_POLY(x.x_), QQBAR_POLY(x.x_));
            acb_set_arb(QQBAR_ENCLOSURE(x.x_), b);
            out.push_back(std::move(x));
        }
        arb_clear(s);
        arb_clear(den);
        arb_clear(lo);
        arb_clear(hi);
    }

    static std::vector<RealRoot> real_roots_impl(const std::vector<Rational>& c, bool nonneg_only) {
        CHOI_RP_SCOPE(nonneg_only ? RootsNonneg : RootsAll);
        fmpz_poly_t z;
        fmpz_poly_init(z);
        detail::load_scaled_fmpz_poly(z, c);
        if (fmpz_poly_is_zero(z)) {
            fmpz_poly_clear(z);
            throw std::invalid_argument("choi: roots of the zero polynomial");
        }
        // Same roots for the primitive part with a positive leading coefficient: the key of
        // the memo below. The same polynomials recur across determining sets and events.
        fmpz_poly_primitive_part(z, z);
        if (fmpz_sgn(fmpz_poly_lead(z)) < 0) fmpz_poly_neg(z, z);
        const slong d = fmpz_poly_degree(z);
        if (d <= 0) {
            fmpz_poly_clear(z);
            return {};
        }
        if (d == 1) {  // a z1 x + z0: the rational root -z0 / z1, without qqbar root finding
            CHOI_RP_BUMP(Deg1);
            fmpq_t r;
            fmpq_init(r);
            fmpz_neg(fmpq_numref(r), z->coeffs + 0);
            fmpz_set(fmpq_denref(r), z->coeffs + 1);
            fmpq_canonicalise(r);
            std::vector<RealRoot> out;
            if (!nonneg_only || fmpq_sgn(r) >= 0) {
                RealRoot x;
                qqbar_set_fmpq(x.x_, r);
                out.push_back(std::move(x));
            }
            fmpq_clear(r);
            fmpz_poly_clear(z);
            return out;
        }
        if (d == 2) {
            // The quadratic formula costs less than the memo: building the key, the lock, the
            // lookup and the insertion. Quadratics are also the most common polynomials, and
            // the memo is cleared when it is full: kept out of it, they no longer evict the
            // higher-degree roots it is there for.
            CHOI_RP_BUMP(Deg2);
            std::vector<RealRoot> out;
            append_quad_roots(z, nonneg_only, out);
            fmpz_poly_clear(z);
            std::sort(out.begin(), out.end());
            out.erase(std::unique(out.begin(), out.end()), out.end());
            return out;
        }
        std::vector<mpz_class> key(static_cast<size_t>(fmpz_poly_length(z)));
        for (slong i = 0; i < fmpz_poly_length(z); ++i) fmpz_get_mpz(key[static_cast<size_t>(i)].get_mpz_t(), z->coeffs + i);
        {
            // Check the full-roots memo first (reusable for both real_roots and nonneg_real_roots).
            std::shared_ptr<const std::vector<RealRoot>> hit;
            {
                const std::lock_guard<std::mutex> lock(roots_memo_mutex());
                auto& memo = roots_memo();
                if (auto it = memo.find(key); it != memo.end()) hit = it->second;
            }
            if (hit) {
                CHOI_RP_BUMP(MemoHit);
                fmpz_poly_clear(z);
                if (!nonneg_only) return *hit;
                std::vector<RealRoot> out;
                const RealRoot zero(Rational(0));
                for (const auto& r : *hit)
                    if (r >= zero) out.push_back(r);
                return out;
            }
        }
        if (nonneg_only) {
            std::shared_ptr<const std::vector<RealRoot>> hit;
            {
                const std::lock_guard<std::mutex> lock(nonneg_memo_mutex());
                auto& memo = nonneg_memo();
                if (auto it = memo.find(key); it != memo.end()) hit = it->second;
            }
            if (hit) {
                CHOI_RP_BUMP(MemoHit);
                fmpz_poly_clear(z);
                return *hit;
            }
        }
        CHOI_RP_BUMP(d == 3 ? Deg3 : d == 4 ? Deg4 : Deg5Plus);
        auto remember = [&key, nonneg_only](const std::vector<RealRoot>& roots) {
            auto shared = std::make_shared<const std::vector<RealRoot>>(roots);
            if (nonneg_only) {
                const std::lock_guard<std::mutex> lock(nonneg_memo_mutex());
                auto& memo = nonneg_memo();
                if (memo.size() >= 200000) memo.clear();
                memo.emplace(std::move(key), std::move(shared));
            } else {
                const std::lock_guard<std::mutex> lock(roots_memo_mutex());
                auto& memo = roots_memo();
                if (memo.size() >= 200000) memo.clear();
                memo.emplace(std::move(key), std::move(shared));
            }
        };
        std::vector<RealRoot> out;
        {  // degree >= 3
            // Squarefree decomposition + Sturm root-count filtering so factors with no
            // real (or no positive real) roots skip qqbar complex root isolation entirely.
            // Portable squarefree part: sqf = z / gcd(z, z') (fmpz_poly_squarefree_part
            // requires FLINT >= 3.1, while Ubuntu 24.04 ships FLINT 3.0.1).
            fmpz_poly_t sqf, zp, g;
            fmpz_poly_init(sqf);
            fmpz_poly_init(zp);
            fmpz_poly_init(g);
            fmpz_poly_derivative(zp, z);
            fmpz_poly_gcd(g, z, zp);
            if (fmpz_poly_degree(g) == 0) {
                fmpz_poly_set(sqf, z);
            } else {
#if __FLINT_RELEASE >= __FLINT_RELEASE_NUM(3, 1, 0)
                fmpz_poly_divexact(sqf, z, g);
#else
                // On FLINT 3.0 the quotient is exact because g is a gcd of z and z'.
                fmpz_poly_div(sqf, z, g);
#endif
                fmpz_poly_primitive_part(sqf, sqf);
            }
            fmpz_poly_clear(g);
            fmpz_poly_clear(zp);
            if (fmpz_sgn(fmpz_poly_lead(sqf)) < 0) fmpz_poly_neg(sqf, sqf);
            bool has_zero = false;
            if (fmpz_poly_length(sqf) > 0 && fmpz_is_zero(sqf->coeffs + 0)) {
                has_zero = true;
                fmpz_poly_shift_right(sqf, sqf, 1);
            }
            if (has_zero) out.emplace_back(Rational(0));
            if (fmpz_poly_degree(sqf) >= 3 && divisible_by_t2_plus_1(sqf)) {
                // t^2 + 1 has no real roots: dividing it out leaves the same real roots, and
                // often a degree low enough for the linear and quadratic paths. Every
                // polynomial factored on g2-convex-n128-s0 had this factor, from the 1 + t^2 of
                // the charts' rotation (issue #160). The quotient of a primitive polynomial by
                // a monic one stays primitive, with the same leading coefficient.
                fmpz_poly_t c2, q;
                fmpz_poly_init(c2);
                fmpz_poly_init(q);
                fmpz_poly_set_coeff_si(c2, 0, 1);
                fmpz_poly_set_coeff_si(c2, 2, 1);
                fmpz_poly_div(q, sqf, c2);  // exact: divisibility checked
                fmpz_poly_swap(sqf, q);
                fmpz_poly_clear(q);
                fmpz_poly_clear(c2);
                CHOI_RP_BUMP(CircleStripped);
            }
            const slong sd = fmpz_poly_degree(sqf);
            if (sd == 1) {
                fmpq_t r;
                fmpq_init(r);
                fmpz_neg(fmpq_numref(r), sqf->coeffs + 0);
                fmpz_set(fmpq_denref(r), sqf->coeffs + 1);
                fmpq_canonicalise(r);
                if (!nonneg_only || fmpq_sgn(r) >= 0) {
                    RealRoot x;
                    qqbar_set_fmpq(x.x_, r);
                    out.push_back(std::move(x));
                }
                fmpq_clear(r);
            } else if (sd == 2) {
                append_quad_roots(sqf, nonneg_only, out);
            } else if (sd >= 3) {
                slong n_neg = 0, n_pos = 0;
                bool skip_all = nonneg_only && poly_has_same_sign_coeffs(sqf);
                if (!skip_all) {
                    _fmpz_poly_num_real_roots_sturm(&n_neg, &n_pos, sqf->coeffs, fmpz_poly_length(sqf));
                    skip_all = nonneg_only ? (n_pos == 0) : (n_neg + n_pos == 0);
                }
                if (skip_all) CHOI_RP_BUMP(HighSturmSkip);
                if (!skip_all) {
                    fmpz_poly_factor_t fac;
                    fmpz_poly_factor_init(fac);
                    {
                        CHOI_RP_SCOPE(HighFactor);
                        fmpz_poly_factor(fac, sqf);
                    }
                    for (slong fi = 0; fi < fac->num; ++fi) {
                        fmpz_poly_struct* fp = fac->p + fi;
                        const slong fd = fmpz_poly_degree(fp);
                        if (fd <= 0) continue;
                        if (fd == 1) {
                            fmpq_t r;
                            fmpq_init(r);
                            fmpz_neg(fmpq_numref(r), fp->coeffs + 0);
                            fmpz_set(fmpq_denref(r), fp->coeffs + 1);
                            fmpq_canonicalise(r);
                            if (!nonneg_only || fmpq_sgn(r) >= 0) {
                                RealRoot x;
                                qqbar_set_fmpq(x.x_, r);
                                out.push_back(std::move(x));
                            }
                            fmpq_clear(r);
                        } else if (fd == 2) {
                            append_quad_roots(fp, nonneg_only, out);
                        } else {
                            if (nonneg_only && poly_has_same_sign_coeffs(fp)) continue;
                            slong fn = 0, fpos = 0;
                            _fmpz_poly_num_real_roots_sturm(&fn, &fpos, fp->coeffs, fmpz_poly_length(fp));
                            if (nonneg_only ? (fpos == 0) : (fn + fpos == 0)) continue;
                            CHOI_RP_SCOPE(HighQqbar);
                            qqbar_ptr r = _qqbar_vec_init(fd);
                            qqbar_roots_fmpz_poly(r, fp, QQBAR_ROOTS_IRREDUCIBLE | QQBAR_ROOTS_UNSORTED);
                            for (slong i = 0; i < fd; ++i) {
                                if (!qqbar_is_real(r + i)) continue;
                                if (nonneg_only && qqbar_sgn_re(r + i) < 0) continue;
                                RealRoot x;
                                qqbar_set(x.x_, r + i);
                                out.push_back(std::move(x));
                            }
                            _qqbar_vec_clear(r, fd);
                        }
                    }
                    fmpz_poly_factor_clear(fac);
                }
            }
            fmpz_poly_clear(sqf);
        }
        fmpz_poly_clear(z);
        std::sort(out.begin(), out.end());
        out.erase(std::unique(out.begin(), out.end()), out.end());
        remember(out);
        return out;
    }

   public:
#ifdef CHOI_ROOT_PROFILE
    // Empties both roots memos, so that a profiled run starts cold (issue #165).
    static void clear_memos_for_profiling() {
        {
            const std::lock_guard<std::mutex> lock(roots_memo_mutex());
            roots_memo().clear();
        }
        const std::lock_guard<std::mutex> lock(nonneg_memo_mutex());
        nonneg_memo().clear();
    }
#endif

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

    friend int compare(const RealRoot& a, const RealRoot& b) {
        CHOI_RP_SCOPE(RootCompare);
        return qqbar_cmp_re(a.x_, b.x_);
    }
    friend bool operator<(const RealRoot& a, const RealRoot& b) { return compare(a, b) < 0; }
    friend bool operator>(const RealRoot& a, const RealRoot& b) { return compare(a, b) > 0; }
    friend bool operator<=(const RealRoot& a, const RealRoot& b) { return compare(a, b) <= 0; }
    friend bool operator>=(const RealRoot& a, const RealRoot& b) { return compare(a, b) >= 0; }
    friend bool operator==(const RealRoot& a, const RealRoot& b) {
        CHOI_RP_SCOPE(RootEqual);
        return qqbar_equal(a.x_, b.x_);
    }
    friend bool operator!=(const RealRoot& a, const RealRoot& b) { return !(a == b); }

   private:
    static std::map<std::vector<mpz_class>, std::shared_ptr<const std::vector<RealRoot>>>& roots_memo() {
        static std::map<std::vector<mpz_class>, std::shared_ptr<const std::vector<RealRoot>>> m;
        return m;
    }
    static std::mutex& roots_memo_mutex() {
        static std::mutex m;
        return m;
    }
    static std::map<std::vector<mpz_class>, std::shared_ptr<const std::vector<RealRoot>>>& nonneg_memo() {
        static std::map<std::vector<mpz_class>, std::shared_ptr<const std::vector<RealRoot>>> m;
        return m;
    }
    static std::mutex& nonneg_memo_mutex() {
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
    FieldValue() {
        fmpq_poly_init(v_);
        arb_init(ball_);
        arb_zero(ball_);
    }
    FieldValue(int k) : FieldValue(Rational(k)) {}
    FieldValue(const Rational& q) {
        fmpq_poly_init(v_);
        arb_init(ball_);
        fmpq_t f;
        fmpq_init(f);
        detail::to_fmpq(f, q);
        fmpq_poly_set_fmpq(v_, f);
        arb_set_fmpq(ball_, f, 64);
        fmpq_clear(f);
    }
    FieldValue(const FieldValue& o) : K_(o.K_) {
        fmpq_poly_init(v_);
        fmpq_poly_set(v_, o.v_);
        arb_init(ball_);
        arb_set(ball_, o.ball_);
    }
    FieldValue(FieldValue&& o) noexcept : K_(std::move(o.K_)) {
        fmpq_poly_init(v_);
        fmpq_poly_swap(v_, o.v_);
        arb_init(ball_);
        arb_swap(ball_, o.ball_);
    }
    FieldValue& operator=(FieldValue o) noexcept {
        K_ = std::move(o.K_);
        fmpq_poly_swap(v_, o.v_);
        arb_swap(ball_, o.ball_);
        return *this;
    }
    ~FieldValue() {
        fmpq_poly_clear(v_);
        arb_clear(ball_);
    }

    // Release thread-local cached Field objects (must be called before flint_cleanup() on worker exit).
    static void clear_thread_cache() {
        auto& cache = field_cache();
        for (auto& slot : cache) slot.reset();
    }

    // The root r itself, as an element of Q(r).
    static FieldValue generator(const RealRoot& r) {
        if (r.is_rational()) return FieldValue(r.rational_value());
        FieldValue g;
        g.K_ = field_for(r);
        fmpq_poly_set_coeff_si(g.v_, 1, 1);
        arb_set(g.ball_, g.K_->root_arb64);
        return g;
    }
    // p(r) for the polynomial c[0] + c[1] r + ... .
    // The result is the remainder of c modulo r's minimal polynomial, as the earlier Horner
    // scheme (a reduction after every multiplication) gave: the remainder is unique.
    static FieldValue polynomial(const std::vector<Rational>& c, const RealRoot& r) {
        CHOI_RP_SCOPE(FvPolynomial);
        if (c.empty()) return FieldValue(0);
        if (c.size() == 1) return FieldValue(c[0]);
        if (r.is_rational()) {
            const Rational x = r.rational_value();
            Rational acc = 0;
            for (auto it = c.rbegin(); it != c.rend(); ++it) acc = acc * x + *it;
            return FieldValue(acc);
        }
        FieldValue out;
        out.K_ = field_for(r);
        fmpq_t f;
        fmpq_init(f);
        arb_t coeff;
        arb_init(coeff);
        arb_zero(out.ball_);
        detail::load_fmpq_poly(out.v_, c);
        for (size_t i = c.size(); i-- > 0;) {
            detail::to_fmpq(f, c[i]);
            arb_mul(out.ball_, out.ball_, out.K_->root_arb64, 64);
            arb_set_fmpq(coeff, f, 64);
            arb_add(out.ball_, out.ball_, coeff, 64);
        }
        arb_clear(coeff);
        fmpq_clear(f);
        fmpq_poly_rem(out.v_, out.v_, out.K_->modulus);
        return out;
    }
    // Sign of c(x) at a rational x by Horner's rule in double precision (issue #160), or 0 when
    // that cannot decide it. mpq_get_d truncates, so x (kept in the normal range) and every
    // coefficient that converts to a normal double are within 2^-52 of the exact value,
    // relatively. With d = len - 1, the computed value is then within about (4d + 3) 2^-53 S of
    // c(x), where S is the Horner sum of |c_i| |x|^i, plus underflow: at most 3 len conversions
    // or steps lose up to 2^-1022 each, which later steps grow by at most max(1, |x|)^d. err is
    // about twice that, so a value beyond err has the sign of c(x). Non-finite values give 0.
    static int rational_poly_sign_screen(const std::vector<Rational>& c, size_t len, const Rational& x) {
        const double xd = x.get_d(), ax = std::abs(xd);
        if (!(ax < 1e100) || (ax < 1e-280 && sgn(x) != 0)) return 0;
        double acc = c[len - 1].get_d(), sum = std::abs(acc), grow = 1;
        const double g = ax > 1 ? ax : 1;
        for (size_t i = len - 1; i-- > 0;) {
            const double ci = c[i].get_d();
            acc = acc * xd + ci;
            sum = sum * ax + std::abs(ci);
            grow *= g;
        }
        if (!(sum < 1e300) || !(grow < 1e300)) return 0;  // also rejects NaN
        const double n = static_cast<double>(len);
        const double err = (4 * n + 8) * 0x1p-52 * sum + 8 * n * grow * 0x1p-1022;
        if (acc > err) return 1;
        if (acc < -err) return -1;
        return 0;
    }
    // Arb-ball filtered sign of c(r): evaluates c on a 64-bit enclosure of r directly without
    // modular polynomial reduction, falling back to exact FieldValue::polynomial only when the
    // enclosure contains 0.
    static int poly_sign(const std::vector<Rational>& c, const RealRoot& r) {
        size_t len = c.size();
        while (len > 0 && c[len - 1] == 0) --len;
        if (len == 0) return 0;
        if (len == 1) return sgn(c[0]);
        if (r.is_rational()) {
            const Rational x = r.rational_value();
            if (const int s = rational_poly_sign_screen(c, len, x)) return s;
            Rational acc = 0;
            for (size_t i = len; i-- > 0;) acc = acc * x + c[i];
            return sgn(acc);
        }
        arb_t x, acc, coeff;
        arb_init(x);
        arb_init(acc);
        arb_init(coeff);
        r.enclosure(x, 64);
        fmpq_t f;
        fmpq_init(f);
        detail::to_fmpq(f, c[len - 1]);
        arb_set_fmpq(acc, f, 64);
        for (size_t i = len - 1; i-- > 0;) {
            arb_mul(acc, acc, x, 64);
            if (c[i] != 0) {
                detail::to_fmpq(f, c[i]);
                arb_set_fmpq(coeff, f, 64);
                arb_add(acc, acc, coeff, 64);
            }
        }
        fmpq_clear(f);
        int decided = 0;
        if (arb_is_positive(acc)) decided = 1;
        else if (arb_is_negative(acc)) decided = -1;
        arb_clear(x);
        arb_clear(acc);
        arb_clear(coeff);
        if (decided != 0) return decided;
        CHOI_RP_BUMP(PolySignExact);
        return sgn(polynomial(c, r));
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
        // fmpq_poly_t always stores positive denominator, so degree-0 sign is coeff[0]'s sign.
        if (!a.K_ || fmpq_poly_degree(a.v_) <= 0) return fmpz_sgn(a.v_->coeffs + 0);
        if (arb_is_positive(a.ball_)) return 1;
        if (arb_is_negative(a.ball_)) return -1;
        // Nonzero element of Q(r) whose 64-bit propagated ball contains 0: refine until it excludes 0.
        CHOI_RP_SCOPE(FvSgnRefine);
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
        CHOI_RP_SCOPE(FvToRoot);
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
        arb_t y;
        arb_init(y);
        b.enclosure(y, 64);
        int decided = 0;
        if (arb_gt(ball_, y)) decided = 1;
        else if (arb_lt(ball_, y)) decided = -1;
        if (decided == 0) {
            // Re-evaluate directly from reduced polynomial at 64 bits if propagated ball widened.
            arb_t v;
            arb_init(v);
            fmpz_poly_t num;
            fmpz_poly_init(num);
            fmpq_poly_get_numerator(num, v_);
            arb_fmpz_poly_evaluate_arb(v, num, K_->root_arb64, 64);
            arb_div_fmpz(v, v, fmpq_poly_denref(v_), 64);
            fmpz_poly_clear(num);
            if (arb_gt(v, y)) decided = 1;
            else if (arb_lt(v, y)) decided = -1;
            arb_clear(v);
        }
        arb_clear(y);
        if (decided != 0) return decided;
        return compare(to_root(), b);
    }

    friend FieldValue operator+(const FieldValue& a, const FieldValue& b) {
        FieldValue r;
        r.K_ = common(a, b);
        fmpq_poly_add(r.v_, a.v_, b.v_);
        arb_add(r.ball_, a.ball_, b.ball_, 64);
        return r;
    }
    friend FieldValue operator-(const FieldValue& a, const FieldValue& b) {
        FieldValue r;
        r.K_ = common(a, b);
        fmpq_poly_sub(r.v_, a.v_, b.v_);
        arb_sub(r.ball_, a.ball_, b.ball_, 64);
        return r;
    }
    friend FieldValue operator*(const FieldValue& a, const FieldValue& b) {
        CHOI_RP_SCOPE(FvMul);
        FieldValue r;
        r.K_ = common(a, b);
        fmpq_poly_mul(r.v_, a.v_, b.v_);
        if (r.K_) fmpq_poly_rem(r.v_, r.v_, r.K_->modulus);
        arb_mul(r.ball_, a.ball_, b.ball_, 64);
        return r;
    }
    // Division by a nonzero value: b is inverted modulo the minimal polynomial (extended gcd).
    friend FieldValue operator/(const FieldValue& a, const FieldValue& b) {
        CHOI_RP_SCOPE(FvDiv);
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
        arb_inv(inv.ball_, b.ball_, 64);
        return a * inv;
    }
    FieldValue& operator/=(const FieldValue& b) { return *this = *this / b; }
    friend FieldValue operator-(const FieldValue& a) {
        FieldValue r;
        r.K_ = a.K_;
        fmpq_poly_neg(r.v_, a.v_);
        arb_neg(r.ball_, a.ball_);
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
        arb_t root_arb64;     // cached 64-bit enclosure of root
        explicit Field(const RealRoot& r) : root(r) {
            fmpq_poly_init(modulus);
            fmpq_poly_set_fmpz_poly(modulus, QQBAR_POLY(root.raw()));
            arb_init(root_arb64);
            root.enclosure(root_arb64, 64);
        }
        ~Field() {
            fmpq_poly_clear(modulus);
            arb_clear(root_arb64);
        }
        Field(const Field&) = delete;
        Field& operator=(const Field&) = delete;
    };
    // Thread-local LRU cache of active algebraic fields. parallel_for() workers clear this
    // cache before calling flint_cleanup(); caller-owned threads (such as Python threads
    // releasing the GIL in #108) keep cached Field objects until thread exit, so any host
    // that invokes flint_cleanup() on its own thread must call FieldValue::clear_thread_cache()
    // first.
    static std::array<std::shared_ptr<Field>, 4>& field_cache() {
        static thread_local std::array<std::shared_ptr<Field>, 4> cache;
        return cache;
    }
    static std::shared_ptr<Field> field_for(const RealRoot& r) {
        auto& cache = field_cache();
        for (size_t i = 0; i < cache.size(); ++i) {
            if (cache[i] && cache[i]->root == r) {
                if (i != 0) std::swap(cache[0], cache[i]);
                return cache[0];
            }
        }
        CHOI_RP_SCOPE(FieldNew);
        auto f = std::make_shared<Field>(r);
        for (size_t i = cache.size() - 1; i > 0; --i) cache[i] = std::move(cache[i - 1]);
        cache[0] = f;
        return f;
    }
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
    arb_t ball_;

   public:
    // A 64-bit ball containing the value (kept by every operation, issue #102).
    const arb_struct* ball() const { return ball_; }
};

// Exception thrown by ArbFilterFT::sgn when a 64-bit ball enclosure contains 0 with nonzero radius.
struct ArbAmbiguous {};

// 64-bit FLINT Arb interval ring type for speculative filtering in prs::MeshWalker and
// geometric predicates. Every resolved sign (+1, -1, or exact 0) is mathematically guaranteed
// identical to exact FieldValue; any ambiguous ball throws ArbAmbiguous so the caller falls
// back to exact FieldValue arithmetic.
class ArbFilterFT {
   public:
    static constexpr slong prec = 64;
    arb_t v;
    ArbFilterFT() {
        arb_init(v);
        arb_zero(v);
    }
    ArbFilterFT(int k) {
        arb_init(v);
        arb_set_si(v, k);
    }
    ArbFilterFT(const Rational& q) {
        arb_init(v);
        fmpq_t f;
        fmpq_init(f);
        detail::to_fmpq(f, q);
        arb_set_fmpq(v, f, prec);
        fmpq_clear(f);
    }
    explicit ArbFilterFT(const arb_t a) {
        arb_init(v);
        arb_set(v, a);
    }
    ArbFilterFT(const ArbFilterFT& o) {
        arb_init(v);
        arb_set(v, o.v);
    }
    ArbFilterFT(ArbFilterFT&& o) noexcept {
        arb_init(v);
        arb_swap(v, o.v);
    }
    ArbFilterFT& operator=(ArbFilterFT o) noexcept {
        arb_swap(v, o.v);
        return *this;
    }
    ~ArbFilterFT() { arb_clear(v); }

    friend ArbFilterFT operator+(const ArbFilterFT& a, const ArbFilterFT& b) {
        ArbFilterFT r;
        arb_add(r.v, a.v, b.v, prec);
        return r;
    }
    friend ArbFilterFT operator-(const ArbFilterFT& a, const ArbFilterFT& b) {
        ArbFilterFT r;
        arb_sub(r.v, a.v, b.v, prec);
        return r;
    }
    friend ArbFilterFT operator*(const ArbFilterFT& a, const ArbFilterFT& b) {
        ArbFilterFT r;
        arb_mul(r.v, a.v, b.v, prec);
        return r;
    }
    friend ArbFilterFT operator/(const ArbFilterFT& a, const ArbFilterFT& b) {
        ArbFilterFT r;
        arb_div(r.v, a.v, b.v, prec);
        return r;
    }
    friend ArbFilterFT operator-(const ArbFilterFT& a) {
        ArbFilterFT r;
        arb_neg(r.v, a.v);
        return r;
    }
    friend int sgn(const ArbFilterFT& a) {
        if (arb_is_zero(a.v)) return 0;
        if (arb_is_positive(a.v)) return 1;
        if (arb_is_negative(a.v)) return -1;
        throw ArbAmbiguous{};
    }
};

// Evaluate c[0] + c[1]*x + ... at arb_t x using Horner's method at `prec` bits.
inline void eval_poly_arb(arb_t out, const std::vector<Rational>& c, const arb_t x, slong prec = 64) {
    size_t len = c.size();
    while (len > 0 && c[len - 1] == 0) --len;
    if (len == 0) {
        arb_zero(out);
        return;
    }
    fmpq_t f;
    fmpq_init(f);
    detail::to_fmpq(f, c[len - 1]);
    arb_set_fmpq(out, f, prec);
    if (len > 1) {
        arb_t coeff;
        arb_init(coeff);
        for (size_t i = len - 1; i-- > 0;) {
            arb_mul(out, out, x, prec);
            if (c[i] != 0) {
                detail::to_fmpq(f, c[i]);
                arb_set_fmpq(coeff, f, prec);
                arb_add(out, out, coeff, prec);
            }
        }
        arb_clear(coeff);
    }
    fmpq_clear(f);
}

}  // namespace choi
