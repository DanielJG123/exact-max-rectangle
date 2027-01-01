// Orientations of the rotating axes, and polynomials in t = tan(phi) (Section 4.2).
//
// An orientation is theta = q*pi/2 + atan(t), 0 <= t, as in staircase.hpp. Here q is not
// reduced modulo 4: a rotation that crosses 2*pi continues with q = 4, 5, ..., and the
// local coordinates use q mod 4. Angles compare lexicographically by (q, t). Every
// orientation has exactly one representation (theta = (q+1)*pi/2 is (q+1, 0), never
// "t = infinity in quadrant q").
//
// In quadrant q the local coordinates of a fixed point are linear in t (Lin). Every
// event of the staircase is a root t >= 0 of a polynomial with rational coefficients
// built from them; exact signs at an event angle are signs in Q(t*), and the sign "just
// after" an event is the sign of the first nonzero derivative at t*.
#pragma once

#include "choi/algebraic.hpp"
#include "prs/polygon.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <ostream>
#include <utility>
#include <vector>

namespace choi {

struct Angle {
    int q = 0;
    RealRoot t;
    Angle() : t(Rational(0)) {}
    Angle(int q_, RealRoot t_) : q(q_), t(std::move(t_)) {}
    Angle(int q_, const Rational& t_) : q(q_), t(t_) {}
    int quadrant() const { return ((q % 4) + 4) % 4; }
    // The same orientation k full turns later.
    Angle shifted(int turns) const { return Angle(q + 4 * turns, t); }
    double approx() const { return q * 1.5707963267948966 + std::atan(t.approx()); }
};
inline int compare(const Angle& a, const Angle& b) {
    if (a.q != b.q) return a.q < b.q ? -1 : 1;
    return compare(a.t, b.t);
}
inline bool operator<(const Angle& a, const Angle& b) { return compare(a, b) < 0; }
inline bool operator>(const Angle& a, const Angle& b) { return compare(a, b) > 0; }
inline bool operator<=(const Angle& a, const Angle& b) { return compare(a, b) <= 0; }
inline bool operator>=(const Angle& a, const Angle& b) { return compare(a, b) >= 0; }
inline bool operator==(const Angle& a, const Angle& b) { return compare(a, b) == 0; }
inline bool operator!=(const Angle& a, const Angle& b) { return compare(a, b) != 0; }
inline std::ostream& operator<<(std::ostream& o, const Angle& a) {
    return o << "(q " << a.q << ", t " << a.t.approx() << ")";
}

// A rational angle strictly between a < b (b may be in a later quadrant).
inline Angle angle_between(const Angle& a, const Angle& b) {
    if (!(a < b)) throw std::invalid_argument("choi: angle_between needs a < b");
    if (a.q == b.q) return Angle(a.q, rational_between(a.t, b.t));
    // b is in a later quadrant: pick a t above a.t in a's quadrant.
    return Angle(a.q, rational_between(a.t, RealRoot(rational_strictly_above(a.t))));
}

// Polynomials in t with rational coefficients, lowest degree first.
using Poly = std::vector<Rational>;

inline Poly trim(Poly p) {
    while (!p.empty() && p.back() == 0) p.pop_back();
    return p;
}
// Sums and differences work on the overlapping coefficients and copy the rest (issue #160).
inline Poly operator+(const Poly& a, const Poly& b) {
    const Poly& lng = a.size() >= b.size() ? a : b;
    const Poly& sht = a.size() >= b.size() ? b : a;
    Poly r = lng;
    for (size_t i = 0; i < sht.size(); ++i) mpq_add(r[i].get_mpq_t(), r[i].get_mpq_t(), sht[i].get_mpq_t());
    return trim(std::move(r));
}
inline Poly operator-(const Poly& a) {
    Poly r = a;
    for (auto& c : r) mpq_neg(c.get_mpq_t(), c.get_mpq_t());
    return r;
}
inline Poly operator-(const Poly& a, const Poly& b) {
    Poly r(std::max(a.size(), b.size()));
    for (size_t i = 0; i < r.size(); ++i) {
        if (i < a.size() && i < b.size()) mpq_sub(r[i].get_mpq_t(), a[i].get_mpq_t(), b[i].get_mpq_t());
        else if (i < a.size()) r[i] = a[i];
        else mpq_neg(r[i].get_mpq_t(), b[i].get_mpq_t());
    }
    return trim(std::move(r));
}
namespace poly_detail {
// p = P / d with integer P and d the lcm of p's denominators.
inline void integer_form(const Poly& p, std::vector<mpz_class>& P, mpz_class& d) {
    d = 1;
    bool integral = true;  // every denominator exactly 1 (a non-canonical -1 has lcm 1 too)
    for (const auto& c : p)
        if (mpz_cmp_ui(c.get_den_mpz_t(), 1) != 0) {
            integral = false;
            mpz_lcm(d.get_mpz_t(), d.get_mpz_t(), c.get_den_mpz_t());
        }
    P.resize(p.size());
    for (size_t i = 0; i < p.size(); ++i) {
        if (integral) {
            P[i] = p[i].get_num();
        } else {
            mpz_divexact(P[i].get_mpz_t(), d.get_mpz_t(), p[i].get_den_mpz_t());
            P[i] *= p[i].get_num();
        }
    }
}
}  // namespace poly_detail
// Products over common denominators: a = A / da and b = B / db with integer A and B, so each
// coefficient of ab is an integer sum over da db, reduced once, where the term-by-term product
// reduced every product and every partial sum (issue #160).
inline Poly operator*(const Poly& a, const Poly& b) {
    if (a.empty() || b.empty()) return {};
    std::vector<mpz_class> A, B;
    mpz_class da, db;
    poly_detail::integer_form(a, A, da);
    poly_detail::integer_form(b, B, db);
    const mpz_class den = da * db;
    const bool integral = mpz_cmp_ui(den.get_mpz_t(), 1) == 0;
    const size_t n = a.size() + b.size() - 1;
    Poly r(n);
    mpz_class acc;
    for (size_t k = 0; k < n; ++k) {
        acc = 0;
        const size_t i0 = k + 1 > b.size() ? k + 1 - b.size() : 0, i1 = std::min(k, a.size() - 1);
        for (size_t i = i0; i <= i1; ++i) mpz_addmul(acc.get_mpz_t(), A[i].get_mpz_t(), B[k - i].get_mpz_t());
        mpz_swap(r[k].get_num_mpz_t(), acc.get_mpz_t());
        if (!integral) {
            r[k].get_den() = den;
            r[k].canonicalize();
        }
    }
    return trim(std::move(r));
}
inline Poly derivative(const Poly& p) {
    Poly r;
    for (size_t i = 1; i < p.size(); ++i) r.push_back(p[i] * Rational(static_cast<long>(i)));
    return trim(r);
}

// A rational function N/D of t.
struct Frac {
    Poly N, D;
};
inline Frac frac(const Poly& p) { return {p, Poly{Rational(1)}}; }

// p(t*) in Q(t*).
inline FieldValue value_at(const Poly& p, const RealRoot& t) { return FieldValue::polynomial(p, t); }
inline FieldValue value_at(const Frac& f, const RealRoot& t) { return value_at(f.N, t) / value_at(f.D, t); }

inline int sign_at(const Poly& p, const RealRoot& t) { return p.empty() ? 0 : FieldValue::poly_sign(p, t); }
// Arb-filtered evaluation of f(x) = f.N(x) / f.D(x); returns false if f.D(x)'s ball contains 0.
inline bool eval_frac_arb(arb_t out, const Frac& f, const arb_t x, slong prec = 64) {
    arb_t n, d;
    arb_init(n);
    arb_init(d);
    eval_poly_arb(d, f.D, x, prec);
    bool ok = !arb_contains_zero(d);
    if (ok) {
        eval_poly_arb(n, f.N, x, prec);
        arb_div(out, n, d, prec);
    }
    arb_clear(n);
    arb_clear(d);
    return ok;
}
// Sign of p(t) - f(t), where f.D(t) != 0: arb-filtered, exact when the ball contains 0.
inline int sign_poly_minus_frac(const Poly& p, const Frac& f, const RealRoot& t) {
    arb_t x, a, v;
    arb_init(x);
    arb_init(a);
    arb_init(v);
    t.enclosure(x, 64);
    int decided = 0;
    if (eval_frac_arb(v, f, x, 64)) {
        eval_poly_arb(a, p, x, 64);
        arb_sub(a, a, v, 64);
        if (arb_is_positive(a)) decided = 1;
        else if (arb_is_negative(a)) decided = -1;
    }
    arb_clear(x);
    arb_clear(a);
    arb_clear(v);
    if (decided != 0) return decided;
    return sgn(value_at(p, t) - value_at(f, t));
}
// Arb-filtered check of whether f(t) is defined and strictly below `bound` (exact fallback on
// overlap). Rational t takes the same filter (issue #160).
inline bool frac_below(const Frac& f, const RealRoot& t, const RealRoot& bound) {
    {
        arb_t x, val, b;
        arb_init(x);
        arb_init(val);
        arb_init(b);
        t.enclosure(x, 64);
        int decided = 0;
        if (eval_frac_arb(val, f, x, 64)) {
            bound.enclosure(b, 64);
            if (arb_lt(val, b)) decided = 1;
            else if (arb_ge(val, b)) decided = -1;
        }
        arb_clear(x);
        arb_clear(val);
        arb_clear(b);
        if (decided != 0) return decided > 0;
    }
    return sign_at(f.D, t) != 0 && value_at(f, t).below(bound);
}
// Sign of p on (t*, t* + epsilon): the sign of its first nonzero derivative at t*.
inline int sign_after(const Poly& p0, const RealRoot& t) {
    if (const int s = sign_at(p0, t)) return s;  // the common case, without copying p0 (issue #160)
    Poly p = p0;
    while (!p.empty()) {
        const int s = sign_at(p, t);
        if (s != 0) return s;
        p = derivative(p);
    }
    return 0;
}
inline int sign_after(const Frac& f, const RealRoot& t) { return sign_after(f.N, t) * sign_after(f.D, t); }
// Sign of p on (t* - epsilon, t*): by Taylor's theorem at t*, (-1)^k times the sign of the
// first nonzero derivative p^(k)(t*). No roots of p are needed (issue #165): this replaces
// sampling p at a rational between t* and the nearest root below it, which gives the same
// sign. A polynomial in t extends past its chart, so this also holds at t* = 0.
inline int sign_before(const Poly& p0, const RealRoot& t) {
    if (const int s = sign_at(p0, t)) return s;  // the common case, without copying p0 (issue #160)
    Poly p = p0;
    for (int k = 0; !p.empty(); ++k) {
        const int s = sign_at(p, t);
        if (s != 0) return k % 2 == 0 ? s : -s;
        p = derivative(p);
    }
    return 0;
}

// True if p has no real root in the closed interval [a, b] ([a, +infinity) when b is empty),
// proved by Descartes' rule of signs (issue #150); false when the rule cannot tell. The
// interval is mapped onto s in [0, +infinity): t = (a + b s) / (1 + s), with
// H(s) = (1 + s)^d p(t), or t = a + s with H(s) = p(a + s). H(0) = p(a), and for finite b the
// coefficient of s^d is p(b). If both ends are nonzero and the coefficients of H have no sign
// change, H has no root in [0, +infinity), so p has none in the interval.
inline bool no_root_in(const Poly& p, const Rational& a, const std::optional<Rational>& b) {
    size_t len = p.size();
    while (len > 0 && p[len - 1] == 0) --len;
    if (len == 0) return false;
    if (len == 1) return true;
    const size_t d = len - 1;
    std::vector<Rational> H(len, Rational(0)), Qpow(len, Rational(0)), next(len, Rational(0));
    H[0] = p[d];
    Qpow[0] = 1;
    const Rational slope = b ? *b : Rational(1);
    for (size_t i = d, k = 0; i-- > 0;) {
        ++k;  // H has degree at most k - 1 here
        // H = H * P, with P = a + b s (finite b) or a + s.
        for (size_t j = 0; j <= k; ++j) {
            next[j] = 0;
            if (j < k) next[j] += H[j] * a;
            if (j > 0) next[j] += H[j - 1] * slope;
        }
        std::swap(H, next);
        if (b) {  // Qpow = Qpow * (1 + s), then H += p_i Qpow
            for (size_t j = k; j > 0; --j) Qpow[j] += Qpow[j - 1];
            if (p[i] != 0)
                for (size_t j = 0; j <= k; ++j) H[j] += p[i] * Qpow[j];
        } else {
            H[0] += p[i];
        }
    }
    if (H[0] == 0) return false;             // p(a) = 0
    if (b && H[d] == 0) return false;        // p(b) = 0
    int last = 0;
    for (size_t j = 0; j <= d; ++j) {
        const int s = sgn(H[j]);
        if (s == 0) continue;
        if (last != 0 && s != last) return false;
        last = s;
    }
    return true;
}

// no_root_in on 64-bit balls (issue #150): p's coefficients are converted once, then each call
// runs the same transformation in Arb. True only when every coefficient of H has a proven sign
// and the signs do not change, so p has no root in [a, b] ([a, +infinity) when b is empty);
// false when the balls cannot tell, and the caller then uses the exact test.
class BallRootFree {
   public:
    explicit BallRootFree(const Poly& p) {
        size_t len = p.size();
        while (len > 0 && p[len - 1] == 0) --len;
        len_ = static_cast<slong>(len);
        c_ = _arb_vec_init(len_ > 0 ? len_ : 1);
        fmpq_t f;
        fmpq_init(f);
        for (slong i = 0; i < len_; ++i) {
            detail::to_fmpq(f, p[static_cast<size_t>(i)]);
            arb_set_fmpq(c_ + i, f, prec);
        }
        fmpq_clear(f);
    }
    ~BallRootFree() { _arb_vec_clear(c_, len_ > 0 ? len_ : 1); }
    BallRootFree(const BallRootFree&) = delete;
    BallRootFree& operator=(const BallRootFree&) = delete;

    // The interval's ends as balls, converted once for several polynomials.
    class Ends {
       public:
        Ends(const Rational& a, const std::optional<Rational>& b) : finite(b.has_value()) {
            arb_init(A);
            arb_init(S);
            fmpq_t f;
            fmpq_init(f);
            detail::to_fmpq(f, a);
            arb_set_fmpq(A, f, prec);
            if (b) {
                detail::to_fmpq(f, *b);
                arb_set_fmpq(S, f, prec);
            } else {
                arb_one(S);
            }
            fmpq_clear(f);
        }
        ~Ends() {
            arb_clear(S);
            arb_clear(A);
        }
        Ends(const Ends&) = delete;
        Ends& operator=(const Ends&) = delete;
        arb_t A, S;
        bool finite;
    };

    bool operator()(const Rational& a, const std::optional<Rational>& b) const { return (*this)(Ends(a, b)); }
    bool operator()(const Ends& e) const {
        if (len_ < 2) return len_ == 1;
        const slong d = len_ - 1;
        arb_ptr H = _arb_vec_init(3 * len_);
        arb_ptr Q = H + len_, next = Q + len_;
        const arb_struct* A = e.A;
        const arb_struct* S = e.S;
        const bool b = e.finite;
        arb_set(H, c_ + d);
        arb_one(Q);
        for (slong i = d, k = 0; i-- > 0;) {
            ++k;
            for (slong j = 0; j <= k; ++j) {
                arb_zero(next + j);
                if (j < k) arb_mul(next + j, H + j, A, prec);
                if (j > 0) arb_addmul(next + j, H + j - 1, S, prec);
            }
            _arb_vec_swap(H, next, k + 1);
            if (b) {
                for (slong j = k; j > 0; --j) arb_add(Q + j, Q + j, Q + j - 1, prec);
                for (slong j = 0; j <= k; ++j) arb_addmul(H + j, c_ + i, Q + j, prec);
            } else {
                arb_add(H, H, c_ + i, prec);
            }
        }
        bool ok = true;
        int last = 0;
        for (slong j = 0; j <= d && ok; ++j) {
            const int s = arb_is_positive(H + j) ? 1 : arb_is_negative(H + j) ? -1 : 0;
            if (s == 0 || (last != 0 && s != last)) ok = false;
            last = s;
        }
        _arb_vec_clear(H, 3 * len_);
        return ok;
    }

   private:
    static constexpr slong prec = 64;
    arb_ptr c_ = nullptr;
    slong len_ = 0;
};

// Local coordinates of a fixed point in quadrant q: X = x0 + x1 t, Y = y0 + y1 t.
struct LocalLin {
    Poly X, Y;
};
// Rotating (X, Y) to (Y, -X) once per quadrant gives, for q = 0..3, X0 = x, y, -x, -y and
// Y0 = y, -x, -y, x; then X = X0 + Y0 t and Y = Y0 - X0 t. The coefficients are built in place:
// the loop of rational temporaries and by-value trims was 4.8% of g2-mild-n64-s0 (issue #160).
inline LocalLin local_lin(const prs::Point& p, int quadrant) {
    const int q = ((quadrant % 4) + 4) % 4;
    const Rational& a = (q % 2 == 0) ? p.x : p.y;  // |X0|
    const Rational& b = (q % 2 == 0) ? p.y : p.x;  // |Y0|
    const bool neg_a = q >= 2, neg_b = q == 1 || q == 2;
    auto put = [](Poly& P, const Rational& v, bool neg) {
        P.emplace_back(v);
        if (neg) mpq_neg(P.back().get_mpq_t(), P.back().get_mpq_t());
    };
    auto trim_in_place = [](Poly& P) {
        while (!P.empty() && sgn(P.back()) == 0) P.pop_back();
    };
    LocalLin r;
    r.X.reserve(2);
    r.Y.reserve(2);
    put(r.X, a, neg_a);
    put(r.X, b, neg_b);
    put(r.Y, b, neg_b);
    put(r.Y, a, !neg_a);
    trim_in_place(r.X);
    trim_in_place(r.Y);
    return r;
}

// Roots t >= 0 of p in quadrant q, as angles (q unchanged), increasing. An identically
// zero polynomial has no isolated roots: it is reported by `degenerate`.
inline std::vector<Angle> roots_in_quadrant(const Poly& p0, int q, bool* degenerate = nullptr) {
    std::vector<Angle> out;
    const Poly p = trim(p0);
    if (p.empty()) {
        if (degenerate) *degenerate = true;
        return out;
    }
    if (p.size() < 2) return out;
    for (auto& r : RealRoot::nonneg_real_roots(p)) out.emplace_back(q, std::move(r));
    return out;
}

// Local axis directions.
enum class Dir { PlusX, PlusY, MinusX, MinusY };

// World vector of the local axis direction d in quadrant q, as polynomials in t (scaled
// by 1/cos(phi) > 0). It turns counterclockwise as t grows.
inline std::pair<Poly, Poly> world_axis(int quadrant, Dir d) {
    const Rational one(1), zero(0);
    Poly x, y;
    switch (d) {
        case Dir::PlusX: x = {one}; y = {zero, one}; break;
        case Dir::MinusX: x = {-one}; y = {zero, -one}; break;
        case Dir::PlusY: x = {zero, -one}; y = {one}; break;
        case Dir::MinusY: x = {zero, one}; y = {-one}; break;
    }
    for (int k = 0; k < ((quadrant % 4) + 4) % 4; ++k) {  // undo the clockwise quarter turns
        Poly nx = -y, ny = x;
        x = nx;
        y = ny;
    }
    return {trim(x), trim(y)};
}

// World coordinates of the point with local coordinates (X, Y) at rational t in quadrant q.
inline prs::Point world_of(const Rational& X, const Rational& Y, int quadrant, const Rational& t) {
    const Rational s = 1 + t * t;
    Rational x = (X - t * Y) / s, y = (Y + t * X) / s;
    for (int k = 0; k < ((quadrant % 4) + 4) % 4; ++k) {
        Rational nx = -y, ny = x;
        x = nx;
        y = ny;
    }
    return prs::Point(x, y);
}

// The unique orientation theta in [0, 2*pi) at which the vector w - p points along the
// local direction d. p != w.
inline Angle alignment_angle(const prs::Point& p, const prs::Point& w, Dir d) {
    for (int q = 0; q < 4; ++q) {
        const LocalLin A = local_lin(p, q), B = local_lin(w, q);
        const Poly dX = B.X - A.X, dY = B.Y - A.Y;
        // The component across d vanishes, the one along d has the right sign.
        const Poly& across = (d == Dir::PlusX || d == Dir::MinusX) ? dY : dX;
        const Poly& along = (d == Dir::PlusX || d == Dir::MinusX) ? dX : dY;
        const int want = (d == Dir::PlusX || d == Dir::PlusY) ? 1 : -1;
        for (auto& a : roots_in_quadrant(across, q))
            if (sign_at(along, a.t) == want) return a;
    }
    throw std::logic_error("choi: no alignment angle (coincident points?)");
}

// Exact: does the box [x0, x1] x [y0, y1] meet the closed disk with diameter AB? A point C
// with a right angle ACB lies on that circle (Thales), so if the box misses the disk, no such
// C lies in the box at any orientation.
inline bool box_meets_disk(const Rational& x0, const Rational& x1, const Rational& y0, const Rational& y1,
                           const prs::Point& A, const prs::Point& B) {
    const Rational mx2 = A.x + B.x, my2 = A.y + B.y;
    const Rational ex0 = x0 * 2, ex1 = x1 * 2, ey0 = y0 * 2, ey1 = y1 * 2;
    const Rational dx = mx2 < ex0 ? (ex0 - mx2) : (mx2 > ex1 ? (mx2 - ex1) : Rational(0));
    const Rational dy = my2 < ey0 ? (ey0 - my2) : (my2 > ey1 ? (my2 - ey1) : Rational(0));
    const Rational abx = A.x - B.x, aby = A.y - B.y;
    return dx * dx + dy * dy <= abx * abx + aby * aby;
}
// The same test for the bounding box of the segment E1E2.
inline bool segment_box_meets_disk(const prs::Point& E1, const prs::Point& E2, const prs::Point& A,
                                   const prs::Point& B) {
    return box_meets_disk(E1.x < E2.x ? E1.x : E2.x, E1.x > E2.x ? E1.x : E2.x, E1.y < E2.y ? E1.y : E2.y,
                          E1.y > E2.y ? E1.y : E2.y, A, B);
}

// segment_box_meets_disk for polygon vertices, screened in floating point first (issue #160): the
// exact test runs only when the double result is within tol of the boundary. The doubles are
// within an ulp of the vertices, all of magnitude at most M, and every quantity below is at most
// 4M, so the rounding error of lhs - rhs is far below 1e-12 M^2 and tol = 1e-9 M^2 is safe.
class ThalesScreen {
public:
    explicit ThalesScreen(const prs::SimplePolygon& P) : P_(P), x_(P.size()), y_(P.size()) {
        double M = 0;
        for (int i = 0; i < P.size(); ++i) {
            x_[i] = P.vertex(i).x.get_d();
            y_[i] = P.vertex(i).y.get_d();
            M = std::max({M, std::abs(x_[i]), std::abs(y_[i])});
        }
        usable_ = M > 1e-100 && M < 1e100;
        tol_ = 1e-9 * M * M;
    }
    // Does the box of edge (e, e2) meet the closed disk with diameter (a, b)?
    bool edge_meets_disk(int e, int e2, int a, int b) const {
        if (usable_) {
            const double x0 = 2 * std::min(x_[e], x_[e2]), x1 = 2 * std::max(x_[e], x_[e2]);
            const double y0 = 2 * std::min(y_[e], y_[e2]), y1 = 2 * std::max(y_[e], y_[e2]);
            const double mx = x_[a] + x_[b], my = y_[a] + y_[b];
            const double dx = mx < x0 ? x0 - mx : (mx > x1 ? mx - x1 : 0.0);
            const double dy = my < y0 ? y0 - my : (my > y1 ? my - y1 : 0.0);
            const double abx = x_[a] - x_[b], aby = y_[a] - y_[b];
            const double diff = (dx * dx + dy * dy) - (abx * abx + aby * aby);
            if (diff > tol_) return false;
            if (diff < -tol_) return true;
        }
        return segment_box_meets_disk(P_.vertex(e), P_.vertex(e2), P_.vertex(a), P_.vertex(b));
    }

private:
    const prs::SimplePolygon& P_;
    std::vector<double> x_, y_;
    double tol_ = 0;
    bool usable_ = false;
};

// Corner (X, Y) on the line through the edge from E1 to E2 (all in local coordinates):
// (E2.X - E1.X)(Y - E1.Y) - (E2.Y - E1.Y)(X - E1.X) = 0, cleared of denominators.
inline Poly corner_on_line(const Frac& X, const Frac& Y, const LocalLin& E1, const LocalLin& E2) {
    const Poly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
    return dX * (Y.N - E1.Y * Y.D) * X.D - dY * (X.N - E1.X * X.D) * Y.D;
}
// corner_on_line(frac(X), frac(Y), E1, E2), trimmed, for a corner whose X and Y are linear
// polynomials (local_lin coordinates; issue #160): the products of linear factors expanded
// coefficient by coefficient, without general polynomial arithmetic. On the event maps this
// polynomial was most of the cost of the corner-on-edge alignments.
inline Poly corner_on_line_lin(const Poly& X, const Poly& Y, const LocalLin& E1, const LocalLin& E2) {
    if (X.size() > 2 || Y.size() > 2 || E1.X.size() > 2 || E1.Y.size() > 2 || E2.X.size() > 2 || E2.Y.size() > 2)
        return trim(corner_on_line(frac(X), frac(Y), E1, E2));
    static const Rational zero(0);
    auto c = [](const Poly& p, size_t i) -> const Rational& { return i < p.size() ? p[i] : zero; };
    // (u0 + u1 t)(v0 + v1 t) - (w0 + w1 t)(z0 + z1 t), with u = dX, v = Y - E1.Y, w = dY, z = X - E1.X.
    const Rational u0 = c(E2.X, 0) - c(E1.X, 0), u1 = c(E2.X, 1) - c(E1.X, 1);
    const Rational w0 = c(E2.Y, 0) - c(E1.Y, 0), w1 = c(E2.Y, 1) - c(E1.Y, 1);
    const Rational v0 = c(Y, 0) - c(E1.Y, 0), v1 = c(Y, 1) - c(E1.Y, 1);
    const Rational z0 = c(X, 0) - c(E1.X, 0), z1 = c(X, 1) - c(E1.X, 1);
    Poly p{u0 * v0 - w0 * z0, u0 * v1 + u1 * v0 - w0 * z1 - w1 * z0, u1 * v1 - w1 * z1};
    return trim(std::move(p));
}

// Local point evaluated at an angle.
struct LocalValue {
    FieldValue x, y;
};
inline LocalValue local_at(const prs::Point& p, const Angle& a) {
    const LocalLin L = local_lin(p, a.quadrant());
    return {value_at(L.X, a.t), value_at(L.Y, a.t)};
}

// The point c lies on the closed segment [e1, e2] (c is known to be on its line).
inline bool on_closed_segment(const LocalValue& e1, const LocalValue& e2, const LocalValue& c) {
    const FieldValue d1 = (c.x - e1.x) * (e2.x - e1.x) + (c.y - e1.y) * (e2.y - e1.y);
    const FieldValue d2 = (c.x - e2.x) * (e1.x - e2.x) + (c.y - e2.y) * (e1.y - e2.y);
    return sgn(d1) >= 0 && sgn(d2) >= 0;
}

}  // namespace choi
