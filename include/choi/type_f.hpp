// Largest rectangles of type F (journal Section 7, Lemmas 19 to 22; arXiv Lemmas 22 to 25):
// corner contacts on three corners (F1) or on all four (F2), on polygon edges.
//
// Orientations are taken over the full turn, theta = q*pi/2 + atan t (chart q, t >= 0),
// with fixed roles in the axes C_theta, so the paper's "theta' in {theta, theta + pi/2,
// theta + pi, theta + 3pi/2}" is covered by the four charts:
// - F1, Z = {e1, el, e2}: the top-left corner c (the middle one) on e1, the top-right on
//   e2, the bottom-left on el. Gamma_theta(Z) puts c at the midpoint of wt, with w and t
//   the intersections of the line of e1 with those of el and e2, or at the endpoint of e1
//   closer to it (Section 7, Fig. 10(a)).
// - F2, Z = {e1, el, er, e2}: also the bottom-right corner on er, which fixes c (Fig. 10(b)).
// - F1 pinned (reading F12, issue #127): the bottom-left corner at an end of el, or the
//   top-right at an end of e2, where Gamma's midpoint would put that corner off its edge.
//   Gamma clamps c to e1 only, so these rectangles and their own local maxima were missed.
//
// Events (Section 7): (1) two vertices aligned horizontally (vertical alignments are the
// same events a quarter turn away); (2) delta-bar(eta-bar(u)) meets p. At each event the
// procedure finds O(1) DSs by ray shooting, computes the orientations Theta_Z at which
// the area is locally maximal, and the breaking configurations with a cc on an end vertex
// of an edge in Z, and keeps those whose rectangle is in P.
//
// Case-(2) events (gap G3, our method; spec/06): for each vertex u, the leftward and
// rightward feet of u lie on fixed edges between consecutive horizontal alignments of u
// with other vertices. On each such interval the foot's vertical line passes a vertex p
// at the roots of a quadratic. All these candidates of u are sorted, and the edge hit by
// the downward ray from the foot is found once per gap, by ray shooting at a rational
// orientation; it cannot change inside a gap. A candidate (u, p) is an event when that
// edge is incident to p on one side. O(n^2) candidates and shots per u: O(n^3 log n).
//
// Feasibility (Lemma 22): at an orientation theta in Q(t*), Gamma_theta(Z) is in P exactly
// when its four sides are, since P is simple. Each side starts at a corner on a known edge
// of Z, so it is one ray shot with coordinates in Q(t*) (prs::FieldRayShooter, a walk of
// O(log n) triangles, no point location). The earlier O(n) scan in the number field is kept
// as feasible_by_scan, for tests (spec/06).
#pragma once

#include "choi/algebraic.hpp"
#include "choi/area_bounds.hpp"
#include "choi/parallel.hpp"
#include "choi/rotation.hpp"
#include "choi/sweep_stats.hpp"
#include "prs/field_ray_shooter.hpp"
#include "prs/ray_shooter.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdlib>
#include <map>
#include <optional>
#include <set>
#include <tuple>
#include <vector>
#include <stdexcept>

namespace choi {

namespace fdetail {
// Native FLINT fmpq_poly_t wrapper to avoid repeated std::vector<mpq_class> <-> fmpq_poly_t
// conversions and per-coefficient GMP GCD canonicalization during Type F polynomial algebra.
struct QPoly {
    fmpq_poly_t p;
    QPoly() { fmpq_poly_init(p); }
    explicit QPoly(long c) {
        fmpq_poly_init(p);
        fmpq_poly_set_si(p, c);
    }
    QPoly(const QPoly& o) {
        fmpq_poly_init(p);
        fmpq_poly_set(p, o.p);
    }
    QPoly(QPoly&& o) noexcept {
        fmpq_poly_init(p);
        fmpq_poly_swap(p, o.p);
    }
    QPoly& operator=(QPoly o) noexcept {
        fmpq_poly_swap(p, o.p);
        return *this;
    }
    ~QPoly() { fmpq_poly_clear(p); }

    bool is_zero() const { return fmpq_poly_is_zero(p) != 0; }
    slong degree() const { return fmpq_poly_degree(p); }

    static QPoly linear(const Rational& c0, const Rational& c1) {
        QPoly r;
        fmpq_t f;
        fmpq_init(f);
        choi::detail::to_fmpq(f, c0);
        fmpq_poly_set_coeff_fmpq(r.p, 0, f);
        choi::detail::to_fmpq(f, c1);
        fmpq_poly_set_coeff_fmpq(r.p, 1, f);
        fmpq_clear(f);
        return r;
    }
    static QPoly from_poly(const Poly& v) {
        QPoly r;
        choi::detail::load_fmpq_poly(r.p, v);
        return r;
    }
    Poly to_poly() const {
        Poly out;
        const slong len = fmpq_poly_length(p);
        out.reserve(static_cast<size_t>(len));
        fmpq_t f;
        fmpq_init(f);
        for (slong i = 0; i < len; ++i) {
            fmpq_poly_get_coeff_fmpq(f, p, i);
            out.push_back(choi::detail::from_fmpq(f));
        }
        fmpq_clear(f);
        return trim(std::move(out));
    }
    friend QPoly operator+(const QPoly& a, const QPoly& b) {
        QPoly r;
        fmpq_poly_add(r.p, a.p, b.p);
        return r;
    }
    friend QPoly operator-(const QPoly& a, const QPoly& b) {
        QPoly r;
        fmpq_poly_sub(r.p, a.p, b.p);
        return r;
    }
    friend QPoly operator-(const QPoly& a) {
        QPoly r;
        fmpq_poly_neg(r.p, a.p);
        return r;
    }
    friend QPoly operator*(const QPoly& a, const QPoly& b) {
        QPoly r;
        fmpq_poly_mul(r.p, a.p, b.p);
        return r;
    }
    friend bool operator==(const QPoly& a, const QPoly& b) { return fmpq_poly_equal(a.p, b.p) != 0; }
};

struct QLocalLin {
    QPoly X, Y;
};
inline QLocalLin local_lin_q(const prs::Point& pt, int quadrant) {
    Rational X = pt.x, Y = pt.y;
    for (int k = 0; k < ((quadrant % 4) + 4) % 4; ++k) {
        Rational nx = Y, ny = -X;
        X = nx;
        Y = ny;
    }
    return {QPoly::linear(X, Y), QPoly::linear(Y, -X)};
}

struct QFrac {
    QPoly N, D;
    Frac to_frac() const { return {N.to_poly(), D.to_poly()}; }
};
inline QFrac qconst(long c) { return {QPoly(c), QPoly(1)}; }
inline QFrac qlin(const QPoly& p) { return {p, QPoly(1)}; }
inline QFrac qsub(const QFrac& a, const QFrac& b) {
    if (a.D == b.D) return {a.N - b.N, a.D};
    return {a.N * b.D - b.N * a.D, a.D * b.D};
}
inline QFrac qadd(const QFrac& a, const QFrac& b) {
    if (a.D == b.D) return {a.N + b.N, a.D};
    return {a.N * b.D + b.N * a.D, a.D * b.D};
}
inline QFrac qmul(const QFrac& a, const QFrac& b) { return {a.N * b.N, a.D * b.D}; }
inline QFrac qdiv(const QFrac& a, const QFrac& b) { return {a.N * b.D, a.D * b.N}; }
inline QFrac qhalf(const QFrac& a) {
    QFrac r = a;
    fmpq_poly_scalar_mul_si(r.D.p, r.D.p, 2);
    return r;
}
inline QFrac qreduce(QFrac f) {
    if (f.N.is_zero()) return {QPoly(), QPoly(1)};
    if (f.D.degree() <= 0) return f;
    fmpq_poly_t G;
    fmpq_poly_init(G);
    fmpq_poly_gcd(G, f.N.p, f.D.p);
    if (fmpq_poly_degree(G) > 0) {
        fmpq_poly_div(f.N.p, f.N.p, G);
        fmpq_poly_div(f.D.p, f.D.p, G);
    }
    fmpq_poly_clear(G);
    return f;
}
inline QFrac qx_at(const QLocalLin& E1, const QLocalLin& E2, const QFrac& Y) {
    const QPoly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
    return {E1.X * dY * Y.D + (Y.N - E1.Y * Y.D) * dX, dY * Y.D};
}
inline QFrac qy_at(const QLocalLin& E1, const QLocalLin& E2, const QFrac& X) {
    const QPoly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
    return {E1.Y * dX * X.D + (X.N - E1.X * X.D) * dY, dX * X.D};
}
inline QFrac qcorner_gap(const QFrac& X, const QFrac& Y, const QLocalLin& E1, const QLocalLin& E2) {
    return qsub(qmul(qsub(X, qlin(E1.X)), qlin(E2.Y - E1.Y)), qmul(qsub(Y, qlin(E1.Y)), qlin(E2.X - E1.X)));
}
inline QPoly qderiv(const QPoly& a) {
    QPoly r;
    fmpq_poly_derivative(r.p, a.p);
    return r;
}

inline Frac sub(const Frac& a, const Frac& b) {
    if (a.D == b.D) return {a.N - b.N, a.D};
    return {a.N * b.D - b.N * a.D, a.D * b.D};
}
inline Frac add(const Frac& a, const Frac& b) {
    if (a.D == b.D) return {a.N + b.N, a.D};
    return {a.N * b.D + b.N * a.D, a.D * b.D};
}
inline Frac mul(const Frac& a, const Frac& b) { return {a.N * b.N, a.D * b.D}; }
inline Frac div(const Frac& a, const Frac& b) { return {a.N * b.D, a.D * b.N}; }
inline Frac half(const Frac& a) { return {a.N, a.D * Poly{Rational(2)}}; }
inline Frac lin(const Poly& p) { return frac(p); }
// N/D in lowest terms (gcd cancelled), so that no removable 0/0 is mistaken for a
// degenerate rectangle.
inline Frac reduce(const Frac& f) {
    if (trim(f.N).empty()) return {Poly{}, Poly{Rational(1)}};
    const Poly td = trim(f.D);
    if (td.size() <= 1) return {trim(f.N), td};
    QFrac qf{QPoly::from_poly(f.N), QPoly::from_poly(td)};
    return qreduce(std::move(qf)).to_frac();
}
inline Rational eval(const Poly& p, const Rational& t) {
    Rational r = 0;
    for (auto it = p.rbegin(); it != p.rend(); ++it) r = r * t + *it;
    return r;
}
// x on the line E1 E2 at height Y; y on it at abscissa X.
inline Frac x_at(const LocalLin& E1, const LocalLin& E2, const Frac& Y) {
    const Poly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
    return {E1.X * dY * Y.D + (Y.N - E1.Y * Y.D) * dX, dY * Y.D};
}
inline Frac y_at(const LocalLin& E1, const LocalLin& E2, const Frac& X) {
    const Poly dX = E2.X - E1.X, dY = E2.Y - E1.Y;
    return {E1.Y * dX * X.D + (X.N - E1.X * X.D) * dY, dX * X.D};
}
}  // namespace fdetail

// A DS of type F in canonical roles. F1: br == -1. shape (F1 only): which constraint fixes
// c on e1. Mid, EndA and EndB are Gamma's (c at the midpoint of wt, or at the start or end of
// e1). ElA and ElB pin the bottom-left corner at the start or end of el, E2A and E2B the
// top-right corner at the start or end of e2 (reading F12, issue #127): there the midpoint
// would put that corner off its edge, and the area is largest with the corner at the vertex.
struct FDS {
    enum Shape { Mid = 0, EndA = 1, EndB = 2, Fixed = 3, ElA = 4, ElB = 5, E2A = 6, E2B = 7 };
    int e1 = -1, e2 = -1, el = -1, er = -1;
    Shape shape = Mid;
    bool f2() const { return er >= 0; }
    // F1 with the bottom-left (top-right) corner pinned at a vertex of el (e2).
    bool pinned_left() const { return !f2() && (shape == ElA || shape == ElB); }
    bool pinned_right() const { return !f2() && (shape == E2A || shape == E2B); }
    bool operator<(const FDS& o) const {
        return std::tie(e1, e2, el, er, shape) < std::tie(o.e1, o.e2, o.el, o.er, o.shape);
    }
    bool operator==(const FDS& o) const { return !(*this < o) && !(o < *this); }
};

struct FCandidate {
    FDS Z;
    Angle th;
    RealRoot area;
    bool bc;  // a breaking configuration (cc on an end vertex), else a maximal configuration
};

class TypeF {
   public:
    explicit TypeF(const prs::RayShooter& R, bool has_collinear = false)
        : R_(R), FR_(R), FR_rat_(R), walker_arb_(R.mesh()), P_(R.polygon()), n_(P_.size()),
          convex_(P_.strictly_convex()), has_collinear_(has_collinear), thales_(P_) {
        // Every vertex in every quadrant's local coordinates, built once (issue #160): V and Vq
        // were rebuilt, with their Rational copies, at every use in generate() and evaluate().
        V_.resize(static_cast<size_t>(n_));
        Vq_.resize(static_cast<size_t>(n_));
        for (int i = 0; i < n_; ++i)
            for (int q = 0; q < 4; ++q) {
                V_[static_cast<size_t>(i)][static_cast<size_t>(q)] = local_lin(P_.vertex(i), q);
                Vq_[static_cast<size_t>(i)][static_cast<size_t>(q)] = fdetail::local_lin_q(P_.vertex(i), q);
            }
    }
    // Tests: also run feasible_by_scan at every feasibility check and verify every ArbFilterFT
    // rejection against the exact FieldValue path, counting disagreements.
    void set_cross_check(bool on) { cross_check_ = on; }
    // Tests (issue #102): enable ArbFilterFT rejection cross-checking across all TypeF instances
    // (including those created internally by largest() / largest_rectangle_full()).
    static std::atomic<bool>& arb_cross_check_flag() {
        static std::atomic<bool> on{false};
        return on;
    }
    static std::atomic<long>& global_arb_filter_rejections() {
        static std::atomic<long> count{0};
        return count;
    }
    static std::atomic<long>& global_arb_filter_disagreements() {
        static std::atomic<long> count{0};
        return count;
    }
    struct ArbCrossCheckScope {
        bool prev;
        explicit ArbCrossCheckScope(bool on = true) : prev(arb_cross_check_flag().exchange(on)) {}
        ~ArbCrossCheckScope() { arb_cross_check_flag().store(prev); }
        ArbCrossCheckScope(const ArbCrossCheckScope&) = delete;
        ArbCrossCheckScope& operator=(const ArbCrossCheckScope&) = delete;
    };
    // Tests: generate the DSs the earlier way (separate vertex tables, alignment polynomials
    // rebuilt per gap), the reference for issue #50's generator.
    void set_reference_generation(bool on) { reference_generation_ = on; }
    // Tests (issue #50): exact generated determining sets and event keys recorded by generate().
    struct GenerationTrace {
        struct Case1Event {
            Angle th;
            int u, v;
            bool operator<(const Case1Event& o) const { return std::tie(th, u, v) < std::tie(o.th, o.u, o.v); }
            bool operator==(const Case1Event& o) const { return th == o.th && u == o.u && v == o.v; }
        };
        struct Case2Candidate {
            bool right_foot;
            Angle th;
            int u, p;
            bool operator<(const Case2Candidate& o) const {
                return std::tie(right_foot, th, u, p) < std::tie(o.right_foot, o.th, o.u, o.p);
            }
            bool operator==(const Case2Candidate& o) const {
                return right_foot == o.right_foot && th == o.th && u == o.u && p == o.p;
            }
        };
        struct Case2Event {
            Angle th;
            int u, p;
            bool operator<(const Case2Event& o) const { return std::tie(th, u, p) < std::tie(o.th, o.u, o.p); }
            bool operator==(const Case2Event& o) const { return th == o.th && u == o.u && p == o.p; }
        };
        std::vector<Case1Event> case1_events;
        std::vector<Case2Candidate> case2_candidates;
        std::vector<Case2Event> case2_events;
        std::set<FDS> ds;
    };
    void set_generation_trace(GenerationTrace* trace) { generation_trace_ = trace; }

    // --- Gamma_theta(Z) in chart q ------------------------------------------------
    struct Rect {
        Frac L, B, R, T;
        Frac s;  // parameter of c along e1 (0 at e1's start, 1 at its end)
        fdetail::QFrac qL, qB, qR, qT, qs;  // native FLINT fmpq_poly_t forms (no re-conversion)
    };
    const LocalLin& V(int i, int q) const { return V_[static_cast<size_t>(i)][static_cast<size_t>(((q % 4) + 4) % 4)]; }
    const fdetail::QLocalLin& Vq(int i, int q) const {
        return Vq_[static_cast<size_t>(i)][static_cast<size_t>(((q % 4) + 4) % 4)];
    }
    // Gamma_theta(Z)'s sides as rational functions of t: deterministic, so memoized. One
    // evaluation asks for the same (Z, q) many times (area, its BC polynomials, feasibility
    // and the shape test at every candidate angle). The cache scales with n and clears when full.
    const Rect& rect(const FDS& Z, int q) const {
        const auto key = std::make_pair(Z, q);
        auto& cache = worker_ ? worker_->rect_cache : rect_cache_;
        auto it = cache.find(key);
        if (it != cache.end()) return it->second;
        const size_t cap = std::max<size_t>(4096, static_cast<size_t>(n_) * 256);
        if (cache.size() >= cap) cache.clear();
        return cache.emplace(key, compute_rect(Z, q)).first->second;
    }
    Rect compute_rect(const FDS& Z, int q) const {
        using namespace fdetail;
        const QLocalLin &A = Vq(Z.e1, q), &Bv = Vq(P_.next(Z.e1), q);
        const QLocalLin &E2a = Vq(Z.e2, q), &E2b = Vq(P_.next(Z.e2), q), &Ela = Vq(Z.el, q), &Elb = Vq(P_.next(Z.el), q);
        // c(s) = A + s (Bv - A): X = aX + s dX, Y = aY + s dY.
        const QFrac aX = qlin(A.X), aY = qlin(A.Y), dX = qlin(Bv.X - A.X), dY = qlin(Bv.Y - A.Y);
        // Width W(s) = x_e2(c_y) - c_x and height H(s) = c_y - y_el(c_x) are linear in s:
        // value at s = 0 and slope.
        auto at_s = [&](const QFrac& s) { return std::make_pair(qadd(aX, qmul(s, dX)), qadd(aY, qmul(s, dY))); };
        auto W = [&](const QFrac& s) {
            const auto [cx, cy] = at_s(s);
            return qsub(qx_at(E2a, E2b, cy), cx);
        };
        auto H = [&](const QFrac& s) {
            const auto [cx, cy] = at_s(s);
            return qsub(cy, qy_at(Ela, Elb, cx));
        };
        const QFrac zero = qconst(0), one = qconst(1);
        if (Z.pinned_left() || Z.pinned_right()) {
            // One corner at a vertex w (reading F12). Bottom-left at w: the left side is
            // x = w_x, so c is on the line of e1 above w and the top-right on the line of e2
            // level with c. Top-right at w: c is on the line of e1 level with w and the
            // bottom-left on the line of el below c.
            QFrac qL, qB, qR, qT;
            if (Z.pinned_left()) {
                const QLocalLin& W = Vq(Z.shape == FDS::ElA ? Z.el : P_.next(Z.el), q);
                qL = qlin(W.X);
                qB = qlin(W.Y);
                qT = qreduce(qy_at(A, Bv, qL));
                qR = qreduce(qx_at(E2a, E2b, qT));
            } else {
                const QLocalLin& W = Vq(Z.shape == FDS::E2A ? Z.e2 : P_.next(Z.e2), q);
                qR = qlin(W.X);
                qT = qlin(W.Y);
                qL = qreduce(qx_at(A, Bv, qT));
                qB = qreduce(qy_at(Ela, Elb, qL));
            }
            // c's parameter along e1, (c - A) . d / |d|^2: its denominator is (1 + t^2) |e1|^2,
            // never 0, whichever way e1 points.
            const QFrac dd = qadd(qmul(dX, dX), qmul(dY, dY));
            QFrac qs = qreduce(qdiv(qadd(qmul(qsub(qL, aX), dX), qmul(qsub(qT, aY), dY)), dd));
            return {qL.to_frac(), qB.to_frac(), qR.to_frac(), qT.to_frac(), qs.to_frac(),
                    std::move(qL), std::move(qB), std::move(qR), std::move(qT), std::move(qs)};
        }
        QFrac qs;
        if (!Z.f2()) {
            if (Z.shape == FDS::EndA) qs = zero;
            else if (Z.shape == FDS::EndB) qs = one;
            else {
                // s_t: W = 0; s_w: H = 0; the midpoint of wt is at their mean.
                const QFrac W0 = W(zero), W1 = qsub(W(one), W0), H0 = H(zero), H1 = qsub(H(one), H0);
                const QFrac st = qdiv(qsub(zero, W0), W1), sw = qdiv(qsub(zero, H0), H1);
                qs = qreduce(qhalf(qadd(st, sw)));
            }
        } else {
            // The bottom-right corner (x_e2(c_y), y_el(c_x)) on the line of er: linear in s.
            const QLocalLin &Ea = Vq(Z.er, q), &Eb = Vq(P_.next(Z.er), q);
            auto G = [&](const QFrac& s0) {
                const auto [cx, cy] = at_s(s0);
                return qcorner_gap(qx_at(E2a, E2b, cy), qy_at(Ela, Elb, cx), Ea, Eb);
            };
            const QFrac G0 = G(zero), G1 = qsub(G(one), G0);
            qs = qreduce(qdiv(qsub(zero, G0), G1));
        }
        QFrac qL, qT;
        if (!Z.f2() && Z.shape == FDS::EndA) {
            qL = aX;
            qT = aY;
        } else if (!Z.f2() && Z.shape == FDS::EndB) {
            qL = qlin(Bv.X);
            qT = qlin(Bv.Y);
        } else {
            auto [cx, cy] = at_s(qs);
            qL = qreduce(std::move(cx));
            qT = qreduce(std::move(cy));
        }
        QFrac qB = qreduce(qy_at(Ela, Elb, qL));
        QFrac qR = qreduce(qx_at(E2a, E2b, qT));
        return {qL.to_frac(), qB.to_frac(), qR.to_frac(), qT.to_frac(), qs.to_frac(),
                std::move(qL), std::move(qB), std::move(qR), std::move(qT), std::move(qs)};
    }
    // (X - E1x) dY - (Y - E1y) dX: zero when (X, Y) is on the line E1 E2.
    static Frac corner_gap(const Frac& X, const Frac& Y, const LocalLin& E1, const LocalLin& E2) {
        using namespace fdetail;
        return sub(mul(sub(X, lin(E1.X)), lin(E2.Y - E1.Y)), mul(sub(Y, lin(E1.Y)), lin(E2.X - E1.X)));
    }
    fdetail::QFrac area_q(const FDS& Z, int q) const {
        using namespace fdetail;
        const Rect& r = rect(Z, q);
        QFrac a = qreduce(qmul(qreduce(qsub(r.qR, r.qL)), qreduce(qsub(r.qT, r.qB))));
        QPoly one_plus_t2;
        fmpq_poly_set_coeff_si(one_plus_t2.p, 0, 1);
        fmpq_poly_set_coeff_si(one_plus_t2.p, 2, 1);
        a.D = a.D * one_plus_t2;
        return a;
    }
    Frac area(const FDS& Z, int q) const { return area_q(Z, q).to_frac(); }
    // A pinned corner depends on its vertex only, not on which edge at the vertex is el (e2):
    // the bottom-left at the end of edge k is the same rectangle as at the start of edge k + 1.
    // Each is kept once, at the start of the edge that leaves the vertex, unless that edge is
    // already in Z (reading F12).
    FDS canonical(FDS Z) const {
        if (Z.f2()) return Z;
        auto free_edge = [&](int e) { return e != Z.e1 && e != Z.e2 && e != Z.el; };
        if (Z.shape == FDS::ElB && free_edge(P_.next(Z.el))) Z.el = P_.next(Z.el), Z.shape = FDS::ElA;
        else if (Z.shape == FDS::E2B && free_edge(P_.next(Z.e2))) Z.e2 = P_.next(Z.e2), Z.shape = FDS::E2A;
        return Z;
    }
    // Where a pinned corner at w can be, as arcs of directions of its wedge's first side a:
    // a = u for the bottom-left (the wedge from u to v), a = -u for the top-right (from -u to
    // -v). Three closed arcs must meet pairwise (necessary conditions, exact on the vertices'
    // rational coordinates; touching counts as meeting). False when they do not in chart q,
    // so that no rectangle of Z is oriented in that chart (reading F12):
    // - the wedge is in P's angle at w, from the edge leaving w counterclockwise to the edge
    //   entering it: a from `out` to `back` turned a quarter turn clockwise;
    // - c, on e1, is reached from w along the wedge's other side (v, bottom-left) or its first
    //   (-u, top-right): that direction is between those of e1's ends;
    // - a is in chart q (turned a half turn for the top-right).
    bool pin_fits(const FDS& Z, int q) const {
        if (!Z.pinned_left() && !Z.pinned_right()) return true;
        const int w = Z.shape == FDS::ElA ? Z.el : Z.shape == FDS::ElB ? P_.next(Z.el)
                    : Z.shape == FDS::E2A ? Z.e2 : P_.next(Z.e2);
        using V2 = std::pair<Rational, Rational>;
        const prs::Point& W = P_.vertex(w);
        auto from_w = [&](int i) { return V2{P_.vertex(i).x - W.x, P_.vertex(i).y - W.y}; };
        auto cw = [](const V2& a) { return V2{a.second, -a.first}; };  // a quarter turn clockwise
        auto cross = [](const V2& a, const V2& b) { return Rational(a.first * b.second - a.second * b.first); };
        auto dot = [](const V2& a, const V2& b) { return Rational(a.first * b.first + a.second * b.second); };
        const V2 out = from_w(P_.next(w)), back = from_w(P_.prev(w));
        // The angle at w is below a quarter turn: no wedge fits at any orientation.
        if (sgn(cross(out, back)) >= 0 && sgn(dot(out, back)) > 0) return false;
        // Is p in the counterclockwise arc from a to b (closed)? Angles from a, in [0, 2 pi).
        auto half = [&](const V2& a, const V2& v) {
            const int c = sgn(cross(a, v));
            return c > 0 || (c == 0 && sgn(dot(a, v)) > 0) ? 0 : 1;
        };
        auto in_arc = [&](const V2& a, const V2& b, const V2& p) {
            if (sgn(cross(a, p)) == 0 && sgn(dot(a, p)) > 0) return true;  // p along a
            const int hb = half(a, b), hp = half(a, p);
            if (hp != hb) return hp < hb;
            return sgn(cross(p, b)) >= 0;
        };
        using Arc = std::pair<V2, V2>;
        auto meet = [&](const Arc& x, const Arc& y) { return in_arc(x.first, x.second, y.first) || in_arc(y.first, y.second, x.first); };
        static const int ax[4][2] = {{1, 0}, {0, 1}, {-1, 0}, {0, -1}};
        const int k = ((q + (Z.pinned_right() ? 2 : 0)) % 4 + 4) % 4;
        const Arc chart{V2{Rational(ax[k][0]), Rational(ax[k][1])}, V2{Rational(ax[(k + 1) % 4][0]), Rational(ax[(k + 1) % 4][1])}};
        const Arc wedge{out, cw(back)};
        if (!meet(wedge, chart)) return false;
        V2 ea = from_w(Z.e1), eb = from_w(P_.next(Z.e1));
        if (sgn(cross(ea, eb)) == 0) return true;  // w on the line of e1: no short arc
        if (sgn(cross(ea, eb)) < 0) std::swap(ea, eb);
        if (Z.pinned_left()) ea = cw(ea), eb = cw(eb);  // v = a turned a quarter turn
        const Arc to_e1{ea, eb};
        return meet(to_e1, chart) && meet(to_e1, wedge);
    }
    // F1: the shape is Gamma's (the midpoint on e1, else the closer endpoint) at (q, t).
    // A pinned shape (reading F12) is always taken: feasibility alone decides, and a feasible
    // pinned rectangle is a rectangle in P whichever piece is in force.
    bool active(const FDS& Z, int q, const RealRoot& t) const {
        if (Z.f2() || Z.pinned_left() || Z.pinned_right()) return true;
        FDS M = Z;
        M.shape = FDS::Mid;
        const Frac& sf = rect(M, q).s;
        const int sd = sign_at(sf.D, t);
        if (sd == 0) return false;
        const int sn = sign_at(sf.N, t);
        const int s_sgn = sn * sd;
        if (Z.shape == FDS::EndA) return s_sgn < 0;
        const int s1_sgn = sign_at(sf.N - sf.D, t) * sd;
        if (Z.shape == FDS::Mid) return s_sgn >= 0 && s1_sgn <= 0;
        return s1_sgn > 0;
    }

    // Gamma_theta(Z) is a rectangle in P with its contacts on their (closed) edges, exactly.
    bool feasible(const FDS& Z, int q, const RealRoot& t) const {
        // CHOI_F_FEASIBILITY_SCAN=1: decide by the earlier O(n) scan instead (comparisons).
        static const bool scan_only = std::getenv("CHOI_F_FEASIBILITY_SCAN") != nullptr;
        if (scan_only) return feasible_by_scan(Z, q, t);
        const bool by_rays = feasible_by_rays(Z, q, t);
        if (cross_check_ && feasible_by_scan(Z, q, t) != by_rays) ++st().scan_disagreements;
        return by_rays;
    }
    // Corners on their closed edges (O(1)), then the four sides by ray shooting: from the
    // top-left corner (on e1) rightward and downward, from the top-right (on e2) downward,
    // from the bottom-left (on el) rightward. Each must reach the next corner.
    // At every orientation, a 64-bit FLINT Arb filter first tests width/height, closed
    // edge membership, and speculative MeshWalker<ArbFilterFT> walks to reject clearly
    // infeasible candidates without exact Q(t*) arithmetic; any ambiguous ball falls back to
    // the exact FieldValue path below.
    bool feasible_by_rays(const FDS& Z, int q, const RealRoot& t) const {
        ++st().feasibility_checks;
        const Rect& r = rect(Z, q);
        const bool check_arb = cross_check_ || arb_cross_check_flag().load(std::memory_order_relaxed);
        bool arb_rejected = false;
        {  // rational t too: most candidates are rejected at rational orientations (issue #160)
            ArbFilterFT tx;
            t.enclosure(tx.v, ArbFilterFT::prec);
            arb_t sd_arb;
            arb_init(sd_arb);
            eval_poly_arb(sd_arb, r.s.D, tx.v, ArbFilterFT::prec);
            const bool sd_ok = !arb_contains_zero(sd_arb);
            arb_clear(sd_arb);
            ArbFilterFT L, B, R, T;
            if (sd_ok && eval_frac_arb(L.v, r.L, tx.v) && eval_frac_arb(B.v, r.B, tx.v) &&
                eval_frac_arb(R.v, r.R, tx.v) && eval_frac_arb(T.v, r.T, tx.v)) {
                const ArbFilterFT W = R - L, H = T - B;
                if (arb_is_nonpositive(W.v) || arb_is_nonpositive(H.v)) {
                    arb_rejected = true;
                } else {
                    auto loc_arb = [&](int i) {
                        const LocalLin& l = V(i, q);
                        ArbFilterFT lx, ly;
                        eval_poly_arb(lx.v, l.X, tx.v);
                        eval_poly_arb(ly.v, l.Y, tx.v);
                        return std::make_pair(lx, ly);
                    };
                    // Returns -1 if strictly outside edge e, +1 if strictly interior, 0 if ambiguous/endpoint.
                    auto edge_status = [&](int e, const ArbFilterFT& x, const ArbFilterFT& y) {
                        const auto a = loc_arb(e), b = loc_arb(P_.next(e));
                        const ArbFilterFT d1 = (x - a.first) * (b.first - a.first) + (y - a.second) * (b.second - a.second);
                        if (arb_is_negative(d1.v)) return -1;
                        const ArbFilterFT d2 = (x - b.first) * (a.first - b.first) + (y - b.second) * (a.second - b.second);
                        if (arb_is_negative(d2.v)) return -1;
                        if (arb_is_positive(d1.v) && arb_is_positive(d2.v)) return 1;
                        return 0;
                    };
                    const int s_e1 = edge_status(Z.e1, L, T);
                    const int s_e2 = s_e1 < 0 ? -1 : edge_status(Z.e2, R, T);
                    const int s_el = s_e2 < 0 ? -1 : edge_status(Z.el, L, B);
                    if (s_e1 < 0 || s_e2 < 0 || s_el < 0 || (Z.f2() && edge_status(Z.er, R, B) < 0)) {
                        arb_rejected = true;
                    } else if (arb_is_positive(W.v) && arb_is_positive(H.v) && (s_e1 > 0 || s_e2 > 0 || s_el > 0)) {
                        // Speculative Arb MeshWalker rejection on sides whose source is strictly interior to its edge.
                        const ArbFilterFT denom = ArbFilterFT(1) + tx * tx;
                        auto world_arb = [&](const ArbFilterFT& X, const ArbFilterFT& Y) {
                            ArbFilterFT wx = (X - tx * Y) / denom, wy = (Y + tx * X) / denom;
                            for (int k = 0; k < ((q % 4) + 4) % 4; ++k) {
                                ArbFilterFT nx = -wy;
                                wy = wx;
                                wx = nx;
                            }
                            return std::make_pair(wx, wy);
                        };
                        const auto TL = world_arb(L, T), TR = world_arb(R, T), BL = world_arb(L, B), BR = world_arb(R, B);
                        auto side_fails_arb = [&](int e, int status, const std::pair<ArbFilterFT, ArbFilterFT>& a,
                                                  const std::pair<ArbFilterFT, ArbFilterFT>& b) {
                            if (status <= 0) return false;
                            try {
                                const auto h = walker_arb_.from_edge(R_.mesh().fan[e][0], a.first, a.second,
                                                                     b.first - a.first, b.second - a.second);
                                const ArbFilterFT diff = h.t_num - h.t_den;
                                return arb_is_negative(diff.v) != 0;
                            } catch (const ArbAmbiguous&) {
                                return false;
                            }
                        };
                        if (side_fails_arb(Z.e1, s_e1, TL, TR) || side_fails_arb(Z.e1, s_e1, TL, BL) ||
                            side_fails_arb(Z.e2, s_e2, TR, BR) || side_fails_arb(Z.el, s_el, BL, BR))
                            arb_rejected = true;
                    }
                }
            }
            if (arb_rejected) {
                ++st().arb_filter_rejections;
                if (!check_arb) return false;
            }
        }
        auto exact_feasible = [&]() -> bool {
            for (const Frac* f : {&r.L, &r.B, &r.R, &r.T, &r.s})
                if (sign_at(f->D, t) == 0) return false;
            const FieldValue L = value_at(r.L, t), B = value_at(r.B, t), R = value_at(r.R, t), T = value_at(r.T, t);
            if (sgn(R - L) <= 0 || sgn(T - B) <= 0) return false;
            auto loc = [&](int i) {
                const LocalLin& l = V(i, q);
                return std::make_pair(value_at(l.X, t), value_at(l.Y, t));
            };
            auto on_edge = [&](int e, const FieldValue& x, const FieldValue& y) {  // on the closed segment
                const auto a = loc(e), b = loc(P_.next(e));
                return sgn((x - a.first) * (b.first - a.first) + (y - a.second) * (b.second - a.second)) >= 0 &&
                       sgn((x - b.first) * (a.first - b.first) + (y - b.second) * (a.second - b.second)) >= 0;
            };
            if (!on_edge(Z.e1, L, T) || !on_edge(Z.e2, R, T) || !on_edge(Z.el, L, B)) return false;
            if (Z.f2() && !on_edge(Z.er, R, B)) return false;
            // World coordinates: invert local_lin (X = x + t y, Y = y - t x after q quarter turns).
            const FieldValue tf = FieldValue::generator(t), s = FieldValue(1) + tf * tf;
            auto world = [&](const FieldValue& X, const FieldValue& Y) {
                FieldValue x = (X - tf * Y) / s, y = (Y + tf * X) / s;
                for (int k = 0; k < ((q % 4) + 4) % 4; ++k) {
                    FieldValue nx = -y;
                    y = x;
                    x = nx;
                }
                return std::make_pair(x, y);
            };
            const auto TL = world(L, T), TR = world(R, T), BL = world(L, B), BR = world(R, B);
            auto side = [&](int e, const std::pair<FieldValue, FieldValue>& a, const std::pair<FieldValue, FieldValue>& b) {
                const auto h = FR_.shoot_from_edge(P_.input_edge(e), a.first, a.second, b.first - a.first, b.second - a.second);
                if (!arb_rejected) {
                    ++st().feasibility_shots;
                    st().feasibility_faces += h.faces_visited;
                    st().feasibility_max_faces = std::max(st().feasibility_max_faces, h.faces_visited);
                }
                return h.reaches(FieldValue(1));
            };
            return side(Z.e1, TL, TR) && side(Z.e1, TL, BL) && side(Z.e2, TR, BR) && side(Z.el, BL, BR);
        };
        const bool ok = exact_feasible();
        if (arb_rejected) {
            global_arb_filter_rejections().fetch_add(1, std::memory_order_relaxed);
            if (ok) {
                ++st().arb_filter_disagreements;
                global_arb_filter_disagreements().fetch_add(1, std::memory_order_relaxed);
            }
            return false;
        }
        return ok;
    }
    // The earlier test: O(n) exact scan in Q(t*). No edge meets the open box, and its
    // centre is inside.
    bool feasible_by_scan(const FDS& Z, int q, const RealRoot& t) const {
        const Rect& r = rect(Z, q);
        for (const Frac* f : {&r.L, &r.B, &r.R, &r.T, &r.s})
            if (sign_at(f->D, t) == 0) return false;
        const FieldValue L = value_at(r.L, t), B = value_at(r.B, t), R = value_at(r.R, t), T = value_at(r.T, t);
        if (sgn(R - L) <= 0 || sgn(T - B) <= 0) return false;
        auto loc = [&](int i) {
            const LocalLin& l = V(i, q);
            return std::make_pair(value_at(l.X, t), value_at(l.Y, t));
        };
        auto on_edge = [&](int e, const FieldValue& x, const FieldValue& y) {  // on the closed segment
            const auto a = loc(e), b = loc(P_.next(e));
            return sgn((x - a.first) * (b.first - a.first) + (y - a.second) * (b.second - a.second)) >= 0 &&
                   sgn((x - b.first) * (a.first - b.first) + (y - b.second) * (a.second - b.second)) >= 0;
        };
        if (!on_edge(Z.e1, L, T) || !on_edge(Z.e2, R, T) || !on_edge(Z.el, L, B)) return false;
        if (Z.f2() && !on_edge(Z.er, R, B)) return false;
        // No edge meets the open box, and its centre is inside.
        std::vector<std::pair<FieldValue, FieldValue>> P;
        for (int i = 0; i < n_; ++i) P.push_back(loc(i));
        for (int i = 0; i < n_; ++i)
            if (meets_open_box(P[i], P[P_.next(i)], L, B, R, T)) return false;
        const FieldValue cx = (L + R) / FieldValue(2), cy = (B + T) / FieldValue(2);
        bool inside = false;
        for (int i = 0; i < n_; ++i) {
            const auto &a = P[i], &b = P[P_.next(i)];
            const int sa = sgn(a.second - cy), sb = sgn(b.second - cy);
            if ((sa > 0) == (sb > 0)) continue;
            const FieldValue den = b.second - a.second;
            const FieldValue num = (a.first - cx) * den + (cy - a.second) * (b.first - a.first);
            if (sgn(num) * sgn(den) > 0) inside = !inside;
        }
        return inside;
    }
    static bool meets_open_box(const std::pair<FieldValue, FieldValue>& a, const std::pair<FieldValue, FieldValue>& b,
                               const FieldValue& L, const FieldValue& B, const FieldValue& R, const FieldValue& T) {
        FieldValue lo(0), hi(1);
        bool lo_open = false, hi_open = false;
        auto clip = [&](const FieldValue& p0, const FieldValue& d, const FieldValue& lim, bool upper) {
            if (sgn(d) == 0) return upper ? sgn(lim - p0) > 0 : sgn(p0 - lim) > 0;
            const FieldValue s = (lim - p0) / d;
            if (upper == (sgn(d) > 0)) {
                const int c = sgn(s - hi);
                if (c < 0 || (c == 0 && !hi_open)) hi = s, hi_open = true;
            } else {
                const int c = sgn(s - lo);
                if (c > 0 || (c == 0 && !lo_open)) lo = s, lo_open = true;
            }
            return true;
        };
        const FieldValue dx = b.first - a.first, dy = b.second - a.second;
        if (!clip(a.first, dx, L, false) || !clip(a.first, dx, R, true) || !clip(a.second, dy, B, false) ||
            !clip(a.second, dy, T, true))
            return false;
        const int c = sgn(lo - hi);
        return c < 0 || (c == 0 && !lo_open && !hi_open);
    }

    // Polynomials whose roots are the orientations (chart q) of the BCs with a cc on an
    // end vertex of an edge in Z.
    std::vector<Poly> bc_polys(const FDS& Z, int q) const {
        using namespace fdetail;
        const Rect& r = rect(Z, q);
        std::vector<Poly> out;
        out.reserve(10);
        // The corner (X, Y), on the line of edge e, is at its end w exactly when
        // (corner - w) . (direction of e) = 0. Computed natively in fmpq_poly_t.
        auto at_end = [&](const QFrac& X, const QFrac& Y, int e, int w) {
            const QLocalLin &l = Vq(w, q), &a = Vq(e, q), &b = Vq(P_.next(e), q);
            const QFrac d = qadd(qmul(qsub(X, qlin(l.X)), qlin(b.X - a.X)),
                                 qmul(qsub(Y, qlin(l.Y)), qlin(b.Y - a.Y)));
            out.push_back(qreduce(d).N.to_poly());
        };
        if (Z.shape == FDS::Mid || Z.f2() || Z.pinned_left() || Z.pinned_right()) {  // c at an end of e1
            out.push_back(r.s.N);
            out.push_back((r.qs.N - r.qs.D).to_poly());
        }
        // A pinned corner is at its vertex at every orientation: no condition for it.
        if (!Z.pinned_right())
            for (int w : {Z.e2, P_.next(Z.e2)}) at_end(r.qR, r.qT, Z.e2, w);  // top-right at an end of e2
        if (!Z.pinned_left())
            for (int w : {Z.el, P_.next(Z.el)}) at_end(r.qL, r.qB, Z.el, w);  // bottom-left at an end of el
        if (Z.f2())
            for (int w : {Z.er, P_.next(Z.er)}) at_end(r.qR, r.qB, Z.er, w);  // bottom-right at an end of er
        if (!Z.f2()) {
            // F1 with the free bottom-right corner on an edge of Z itself (reading F11): the
            // bottom side flush with el (el horizontal) or the right side flush with e2 (e2
            // vertical). These are the BCs Z1 + {er} with er = el or er = e2.
            out.push_back(trim(V(P_.next(Z.el), q).Y - V(Z.el, q).Y));
            out.push_back(trim(V(P_.next(Z.e2), q).X - V(Z.e2, q).X));
        }
        return out;
    }

    // Maximal configurations (Theta_Z, feasible) and BCs with a cc on an end vertex
    // (feasible) of Z over the full turn.
    // above: if given, candidates whose area is below it are dropped before their
    // feasibility is tested (pruned mode, spec/08): the area comparison is filtered and cheap,
    // feasibility is not.
    // charts: the chart bounds (chart_bound_sq) already computed by run(), if any (issue #49).
    std::vector<FCandidate> evaluate(const FDS& Z, SweepStats* stats = nullptr, const RealRoot* above = nullptr,
                                     const std::array<Rational, 4>* charts = nullptr,
                                     std::optional<bool> diagonal_disjoint = std::nullopt) const {
        std::vector<FCandidate> out;
        if (diagonal_disjoint ? *diagonal_disjoint : diagonal_sums_disjoint(Z)) {  // no rectangle of Z exists (issue #52)
            ++st().diagonal_skips;
            return out;
        }
        // F1's shape test first: it is a cached rectangle and one evaluation, where feasibility
        // shoots rays; both are exact predicates, so the conjunction is the same (issue #51).
        auto valid = [&](int q, const RealRoot& t) {
            const SweepTimer timer(stats ? &stats->sign_seconds : nullptr);
            if (stats) ++stats->evaluations;
            return active(Z, q, t) && feasible(Z, q, t);
        };
        std::optional<FieldValue> above_sq;
        double fl = 0.0;
        if (above) {
            above_sq = FieldValue::generator(*above) * FieldValue::generator(*above);
            fl = lower_double(*above);
        }
        for (int q = 0; q < 4; ++q) {
            if (!pin_fits(Z, q)) continue;  // a pinned corner's wedge is outside P at w (F12)
            // Pruned mode: skip the chart if no rectangle of Z oriented in it can beat *above.
            if (above_sq && sgn(FieldValue(charts ? (*charts)[static_cast<size_t>(q)] : chart_bound_sq(Z, q)) - *above_sq) < 0)
                continue;
            const fdetail::QFrac Aq = area_q(Z, q);
            const Frac A = Aq.to_frac();
            // Pruned mode: rigorous Arb upper bound on |A(t)| over t in [0, +infinity) before
            // computing derivatives, BC polynomials, or isolating any roots. Only run when A.D
            // has all same-sign coefficients (Descartes guarantees no pole on [0, +infinity),
            // avoiding deep bisection that would fail open at a pole).
            if (above && !A.D.empty() && A.D[0] != 0) {
                const int s0 = sgn(A.D[0]);
                bool no_pos_pole = true;
                for (size_t i = 1; i < A.D.size(); ++i) {
                    const int si = sgn(A.D[i]);
                    if (si != 0 && si != s0) {
                        no_pos_pole = false;
                        break;
                    }
                }
                if (no_pos_pole) {
                    const auto ub = area_upper_bound(A.N, A.D, Rational(0), std::nullopt);
                    if (ub && *ub < fl) continue;
                }
            }
            // One evaluation per angle (issue #51): a stationary root can also be a breaking
            // one, and several breaking polynomials can share a root. Each angle's area, its
            // pruning test and its validity are computed once; both classifications are kept.
            struct AtAngle {
                bool small = false;
                std::optional<bool> ok;
                std::optional<RealRoot> area;
            };
            std::map<RealRoot, AtAngle> seen;
            auto at = [&](const RealRoot& t) -> AtAngle& {
                auto [it, fresh] = seen.try_emplace(t);
                if (fresh) {
                    AtAngle& a = it->second;
                    // equal areas are kept (ties, issue #6)
                    a.small = above && frac_below(A, t, *above);
                }
                return it->second;
            };
            auto take = [&](const Angle& x, bool bc) {
                AtAngle& a = at(x.t);
                if (a.small) return;
                if (!a.ok) a.ok = valid(q, x.t);
                if (!*a.ok) return;
                if (!a.area) a.area = value_at(A, x.t).to_root();
                out.push_back({Z, x, *a.area, bc});
            };
            const fdetail::QPoly gq = fdetail::qderiv(Aq.N) * Aq.D - Aq.N * fdetail::qderiv(Aq.D);
            const Poly g = gq.to_poly();
            if (g.size() >= 2) {
                // Exact local-maximum sign test via Taylor's theorem at a root r >= 0 of g:
                // g turns from > 0 to < 0 at r iff the first nonzero derivative g^(k)(r) has
                // odd order k and negative sign. Avoids negative-root isolation and rational_between.
                const Poly gp = derivative(g);
                auto is_local_max = [&](const RealRoot& r) {
                    int s = sign_at(gp, r);
                    if (s != 0) return s < 0;
                    Poly dk = gp;
                    bool odd = true;
                    while (dk.size() >= 2) {
                        dk = derivative(dk);
                        odd = !odd;
                        s = sign_at(dk, r);
                        if (s != 0) return odd && s < 0;
                    }
                    return false;
                };
                for (const Angle& x : roots_in_quadrant(g, q)) {
                    if (is_local_max(x.t)) take(x, false);
                }
            }
            for (const Poly& p : bc_polys(Z, q))
                for (const auto& x : isolate_condition_angles(p, q, stats)) take(x, true);
        }
        return out;
    }
    // Sign of g just before t, from the derivatives of g at t (choi::sign_before); t may be 0,
    // since the chart's formulas extend past its start.
    static int sign_before(const Poly& g, const RealRoot& t) { return choi::sign_before(g, t); }

    // --- the events ----------------------------------------------------------------
    struct Stats {
        long case1_candidates = 0, case1_events = 0, case2_candidates = 0, case2_events = 0, shots = 0, ds = 0;
        long evaluated = 0, pruned = 0;  // run(stats, lower): DSs evaluated, and skipped by their area bound
        // Issue #49/#52: of `pruned`, the DSs dropped before the sort by F2 diagonal-sum
        // disjointness, then the endpoint-distance bound, then the corner-triangle bound, then
        // the chart bounds (the rest by the loop).
        long pruned_diagonal = 0, pruned_distance = 0, pruned_triangle = 0, pruned_charts = 0;
        long diagonal_skips = 0;  // issue #52: F2 DSs that evaluate() skipped by their diagonal sums
        // Feasibility at the candidate orientations: checks, ray shots, triangles crossed by
        // those shots (total and largest), and disagreements with feasible_by_scan (cross-check).
        long feasibility_checks = 0, feasibility_shots = 0, feasibility_faces = 0, feasibility_max_faces = 0,
             scan_disagreements = 0, arb_filter_rejections = 0, arb_filter_disagreements = 0;
        double generate_seconds = 0, evaluate_seconds = 0;  // run(): wall time of its two halves
    };

    // Fast local x/y coordinate of vertex i at rational t in chart q (no Poly allocation).
    Rational local_x_at(int i, int q, const Rational& t) const {
        const prs::Point& p = P_.vertex(i);
        switch (((q % 4) + 4) % 4) {
            case 0: return p.x + p.y * t;
            case 1: return p.y - p.x * t;
            case 2: return -p.x - p.y * t;
            default: return -p.y + p.x * t;
        }
    }
    Rational local_y_at(int i, int q, const Rational& t) const {
        const prs::Point& p = P_.vertex(i);
        switch (((q % 4) + 4) % 4) {
            case 0: return p.y - p.x * t;
            case 1: return -p.x - p.y * t;
            case 2: return -p.y + p.x * t;
            default: return p.x + p.y * t;
        }
    }

    // O(log n) exact ray shooting on a strictly convex CCW polygon in local axis directions.
    // Returns stored edge index, -1 if ray leaves P immediately, or -2 if ray hits a vertex
    // (caller falls back to general RayShooter so diagnostics match identically).
    int convex_shoot_vertex_minus_x(int u, int q, const Rational& t) const {
        const Rational Yu = local_y_at(u, q, t);
        const Rational Yn = local_y_at(P_.next(u), q, t);
        const Rational Yp = local_y_at(P_.prev(u), q, t);
        if (Yn == Yu || Yp == Yu) return -2;
        if (!(Yn > Yu && Yp < Yu)) return -1;
        // Along CCW chain k = 1..n_-1 from next(u) to prev(u), Yu - Y_k is < 0 then > 0
        // (the horizontal line y = Yu crosses a strictly convex boundary at most twice: at u
        // and at one opposite boundary point).
        int lo = 1, hi = n_ - 1;
        while (lo + 1 < hi) {
            const int mid = lo + (hi - lo) / 2;
            const Rational Ym = local_y_at((u + mid) % n_, q, t);
            if (Ym == Yu) return -2;
            if (Ym > Yu) lo = mid;
            else hi = mid;
        }
        return (u + lo) % n_;
    }

    int convex_shoot_edge_minus_y(int e, const Rational& e1x, const Rational& e2x, const Rational& X, int q,
                                  const Rational& t) const {
        if (X == e1x || X == e2x || e1x == e2x) return -2;
        // For CCW edge (e -> next(e)), downward ray enters P strictly iff e goes right-to-left
        // (e1x > e2x).
        if (e1x < e2x) return -1;
        // Along CCW chain k = 1..n_ from next(e) (x = e2x < X) to e (x = e1x > X),
        // X_k - X changes sign once.
        int lo = 1, hi = n_;
        while (lo + 1 < hi) {
            const int mid = lo + (hi - lo) / 2;
            const Rational Xm = local_x_at((e + mid) % n_, q, t);
            if (Xm == X) return -2;
            if (Xm < X) lo = mid;
            else hi = mid;
        }
        return (e + lo) % n_;
    }

    // Edge hit by the ray from vertex u along local direction d at rational t in chart q,
    // or -1 if the ray leaves P at once.
    int shoot_vertex(int u, int q, const Rational& t, Dir d) const {
        ++st().shots;
        if (convex_ && !reference_generation_ && d == Dir::MinusX) {
            const int hit = convex_shoot_vertex_minus_x(u, q, t);
            if (hit != -2) return hit;
        }
        const auto [px, py] = world_axis(q, d);
        const prs::Hit h = R_.shoot_from_vertex(P_.input_index(u), prs::Point(fdetail::eval(px, t), fdetail::eval(py, t)));
        if (h.t == 0) return -1;
        if (h.kind != prs::Hit::Edge)
            throw std::logic_error("choi: type F ray from vertex " + std::to_string(u) + " (chart " + std::to_string(q) + ", t " +
                                   t.get_str() + ", direction " + std::to_string(static_cast<int>(d)) + ") through a vertex");
        // The shooter's indices follow the caller's ring; the stored ring is counterclockwise
        // (input_edge maps between the two both ways). Review 4: clockwise input.
        return P_.input_edge(h.index);
    }
    int shoot_point(const prs::Point& s, int q, const Rational& t, Dir d) const {
        ++st().shots;
        const auto [px, py] = world_axis(q, d);
        const prs::Hit h = R_.shoot(s, prs::Point(fdetail::eval(px, t), fdetail::eval(py, t)));
        if (h.t == 0) return -1;
        if (h.kind != prs::Hit::Edge)
            throw std::logic_error("choi: type F ray from a point (chart " + std::to_string(q) + ", t " + t.get_str() +
                                   ", direction " + std::to_string(static_cast<int>(d)) + ") through a vertex");
        // The shooter's indices follow the caller's ring; the stored ring is counterclockwise
        // (input_edge maps between the two both ways). Review 4: clockwise input.
        return P_.input_edge(h.index);
    }
    // Downward ray from a known point on stored edge e (no point location).
    int shoot_down_from_edge(int e, const Rational& e1x, const Rational& e2x, const Rational& X, const Rational& Y, int q,
                             const Rational& t) const {
        if (convex_ && !reference_generation_) {
            ++st().shots;
            const int hit = convex_shoot_edge_minus_y(e, e1x, e2x, X, q, t);
            if (hit != -2) return hit;
            --st().shots;
        }
        ++st().shots;
        const prs::Point s = world_of(X, Y, q, t);
        const auto [px, py] = world_axis(q, Dir::MinusY);
        const prs::FieldHit<Rational> h =
            FR_rat_.shoot_from_edge(P_.input_edge(e), s.x, s.y, fdetail::eval(px, t), fdetail::eval(py, t));
        if (sgn(h.t_num) == 0) return -1;
        if (h.kind != prs::Hit::Edge)
            throw std::logic_error("choi: type F ray from a point (chart " + std::to_string(q) + ", t " + t.get_str() +
                                   ", direction " + std::to_string(static_cast<int>(Dir::MinusY)) + ") through a vertex");
        return P_.input_edge(h.index);
    }

    // Piecewise-constant functions of the orientation: breakpoints (sorted Angles over the
    // full turn) and the value on each gap (gap i is after breakpoint i; gap -1 wraps).
    struct Pieces {
        std::vector<Angle> at;
        std::vector<int> value;
        int value_after(const Angle& a) const {  // on the gap just after a
            auto it = std::upper_bound(at.begin(), at.end(), a);
            const size_t i = it == at.begin() ? at.size() - 1 : static_cast<size_t>(it - at.begin()) - 1;
            return value[i];
        }
        int value_before(const Angle& a) const {
            auto it = std::lower_bound(at.begin(), at.end(), a);
            const size_t i = it == at.begin() ? at.size() - 1 : static_cast<size_t>(it - at.begin()) - 1;
            return value[i];
        }
    };
    // The table of the ray k quarter turns ahead (issue #50): value(theta) = L's value at
    // theta + k pi/2. A quarter turn adds one to the chart with t unchanged, so each breakpoint
    // moves back k charts with its value; the cyclic order of (breakpoint, value) pairs, and so
    // the before/after meaning of every entry, is kept. A leftward ray at theta + pi is the
    // rightward ray at theta, and at theta + pi/2 the downward one.
    static Pieces rotated(const Pieces& L, int k) {
        std::vector<std::pair<Angle, int>> v;
        v.reserve(L.at.size());
        for (size_t i = 0; i < L.at.size(); ++i)
            v.push_back({Angle(((L.at[i].quadrant() - k) % 4 + 4) % 4, L.at[i].t), L.value[i]});
        std::sort(v.begin(), v.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        Pieces out;
        for (auto& [a, x] : v) out.at.push_back(std::move(a)), out.value.push_back(x);
        return out;
    }
    // A rational orientation inside the gap after breakpoint i.
    static Angle gap_sample(const std::vector<Angle>& at, size_t i) {
        const Angle& a = at[i];
        const Angle b = i + 1 < at.size() ? at[i + 1] : at[0].shifted(1);
        return angle_between(a, b);
    }
    static std::vector<Angle> full_turn(std::vector<Angle> v) {
        for (int q = 0; q < 4; ++q) v.emplace_back(q, Rational(0));  // chart boundaries
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        return v;
    }

    // Horizontal alignments of u with every other vertex (full turn).
    std::vector<Angle> alignments(int u) const {
        std::vector<Angle> v;
        for (int w = 0; w < n_; ++w) {
            if (w == u) continue;
            for (int q = 0; q < 4; ++q)
                for (auto& a : roots_in_quadrant(V(u, q).Y - V(w, q).Y, q)) v.push_back(a);
        }
        return v;
    }

    // lower: if given, only candidates that can beat it matter (largest(), spec/08). DSs whose
    // area bound (area_bound_sq) is below the running best are skipped; the running best
    // starts at *lower and rises with every feasible candidate found. The candidates
    // returned are then those of the DSs evaluated: the largest of them is F's largest
    // whenever that exceeds *lower.
    // threads > 1 (with lower): the DSs are evaluated on that many threads (parallel.hpp),
    // best first as in the serial loop, sharing the running best. The candidates come back
    // in the serial loop's order; a DS the serial loop would have pruned may be evaluated
    // too (its candidates are below the answer), so `evaluated` and `pruned` can differ
    // from a serial run. `stats` (SweepStats) is not filled by the parallel loop.
    // prepare(): generate the DSs now (largest() does it on a worker thread while types A to E
    // run, or across all threads when there are no A-E tasks); the next run() uses them.
    void prepare(int threads = 1) {
        if (!prepared_) prepared_ = generate(threads);
    }
    // Issue #186: drop the sets with an edge e where reached[e] == 0. `reached` is empty (keep every
    // set) or has one entry per edge (edge i runs from vertex i to next(i)); std::invalid_argument
    // otherwise.
    void skip_edges(std::vector<char> reached) {
        if (!reached.empty() && reached.size() != static_cast<size_t>(n_))
            throw std::invalid_argument("choi: TypeF::skip_edges needs one entry per polygon edge");
        reached_edges_ = std::move(reached);
    }
    std::vector<FCandidate> run(SweepStats* stats = nullptr, const RealRoot* lower = nullptr, int threads = 1) {
        // A negative lower bound prunes nothing (areas are positive); squaring it below would
        // reverse the comparison (review 4).
        const RealRoot zero(Rational(0));
        if (lower && *lower < zero) lower = &zero;
        std::set<FDS> found = prepared_ ? std::move(*prepared_) : generate(threads);
        prepared_.reset();
        if (!reached_edges_.empty())
            for (auto it = found.begin(); it != found.end();) {
                bool skip = false;
                for (int e : {it->e1, it->e2, it->el, it->er})
                    skip = skip || (e >= 0 && !reached_edges_[static_cast<size_t>(e)]);
                it = skip ? found.erase(it) : std::next(it);
            }
        const auto t_evaluate = std::chrono::steady_clock::now();
        struct EvaluateTimer {  // adds the evaluation's wall time on every return below
            Stats& s;
            std::chrono::steady_clock::time_point t0;
            ~EvaluateTimer() { s.evaluate_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }
        } evaluate_timer{stats_, t_evaluate};
        std::vector<FCandidate> out;
        if (!lower) {
            for (const FDS& Z : found)
                for (auto& c : evaluate(Z, stats)) out.push_back(std::move(c));
            return out;
        }
        // Best first: decreasing bound, so the running best rises early. The bound is staged
        // (issue #49): the endpoint-distance bound first, then the corner triangles, then the
        // charts, each set dropped as soon as one stage puts it strictly below the initial floor
        // (equal bounds are kept: ties, issue #6). The last stage's value is area_bound_sq, so the
        // survivors, their bounds and their order are those of computing it for every set, and
        // so are the sets evaluated. Each worker caches its distance, triangle and extent terms
        // by edges (sets share edge pairs), and the chart bounds go on to evaluate().
        const FieldValue lower_sq = FieldValue::generator(*lower) * FieldValue::generator(*lower);
        std::vector<Bounded> order;
        order.reserve(found.size());
        for (const FDS& Z : found) order.push_back({Rational(0), Z, {}, Bounded::Kept, false});
        found.clear();  // release the DS tree before allocating per-worker caches
        {
            std::vector<BoundCache> caches(static_cast<size_t>(std::max(1, threads)));
            parallel_for(order.size(), threads,
                         [&](size_t i, int w) { stage_bounds(order[i], lower_sq, caches[static_cast<size_t>(w)]); });
        }  // release per-worker staging caches before compaction, sorting and evaluation
        size_t keep = 0;
        for (size_t i = 0; i < order.size(); ++i) {
            if (order[i].dropped == Bounded::Kept) {
                if (keep != i) order[keep] = std::move(order[i]);
                ++keep;
            } else {
                switch (order[i].dropped) {
                    case Bounded::Diagonal: ++stats_.pruned_diagonal; break;
                    case Bounded::Distance: ++stats_.pruned_distance; break;
                    case Bounded::Triangle: ++stats_.pruned_triangle; break;
                    case Bounded::Charts: ++stats_.pruned_charts; break;
                    case Bounded::Kept: break;
                }
            }
        }
        const long dropped = static_cast<long>(order.size() - keep);
        stats_.pruned += dropped;
        order.resize(keep);
        order.shrink_to_fit();
        std::stable_sort(order.begin(), order.end(), [](const Bounded& a, const Bounded& b) { return a.bound > b.bound; });
        if (threads > 1) return run_parallel(order, *lower, threads);
        RealRoot best = *lower;
        FieldValue best_sq = lower_sq;
        long evaluated_here = 0;  // this run's (stats_ accumulates over runs; review 4)
        for (const auto& b : order) {
            if (sgn(FieldValue(b.bound) - best_sq) < 0) {  // sorted: every later bound is smaller too
                stats_.pruned += static_cast<long>(order.size()) - evaluated_here;
                break;
            }
            ++stats_.evaluated;
            ++evaluated_here;
            for (auto& c : evaluate(b.Z, stats, &best, &b.charts, b.diagonal_disjoint)) {
                if (c.area > best) {
                    best = c.area;
                    best_sq = FieldValue::generator(best) * FieldValue::generator(best);
                }
                out.push_back(std::move(c));
            }
        }
        return out;
    }

   private:
    // Outward-rounded double bounds of an arb ball.
    static void ball_bounds(const arb_t x, double& lo, double& hi) {
        arf_t f;
        arf_init(f);
        arb_get_lbound_arf(f, x, 64);
        lo = arf_get_d(f, ARF_RND_FLOOR);
        arb_get_ubound_arf(f, x, 64);
        hi = arf_get_d(f, ARF_RND_CEIL);
        arf_clear(f);
    }
    // Certified bounds of a real algebraic number.
    static void enclose(const RealRoot& r, double& lo, double& hi) {
        arb_t x;
        arb_init(x);
        r.enclosure(x, 64);
        ball_bounds(x, lo, hi);
        arb_clear(x);
    }
    // For a quadratic h (exactly three coefficients) with certified distinct real roots of
    // certified signs (none can be 0): bounds of its smaller (k = 0) and larger (k = 1) root,
    // which are RealRoot::real_roots(h)[k]. False if any of that is not certified at 64 bits.
    static bool quadratic_root_enclosures(const Poly& h, double lo[2], double hi[2]) {
        if (h.size() != 3 || h[2] == 0) return false;
        arb_t c0, c1, c2, d, r;
        arb_init(c0), arb_init(c1), arb_init(c2), arb_init(d), arb_init(r);
        fmpq_t f;
        fmpq_init(f);
        arb_t* cs[3] = {&c0, &c1, &c2};
        for (int i = 0; i < 3; ++i) {
            detail::to_fmpq(f, h[static_cast<size_t>(i)]);
            arb_set_fmpq(*cs[i], f, 64);
        }
        fmpq_clear(f);
        arb_mul(d, c1, c1, 64);  // b^2 - 4ac
        arb_mul(r, c0, c2, 64);
        arb_submul_si(d, r, 4, 64);
        bool ok = arb_is_positive(d) != 0;
        if (ok) {
            arb_sqrt(d, d, 64);
            arb_mul_2exp_si(c2, c2, 1);  // 2a
            const bool neg_a = h[2] < 0;
            for (int k = 0; k < 2 && ok; ++k) {
                // (-b - sqrt) / 2a is the smaller root when a > 0, the larger when a < 0.
                const bool minus = (k == 0) != neg_a;
                if (minus) arb_add(r, c1, d, 64);
                else arb_sub(r, c1, d, 64);
                arb_neg(r, r);
                arb_div(r, r, c2, 64);
                ok = arb_is_positive(r) || arb_is_negative(r);
                ball_bounds(r, lo[k], hi[k]);
            }
        }
        arb_clear(c0), arb_clear(c1), arb_clear(c2), arb_clear(d), arb_clear(r);
        return ok;
    }

    // Fast nonnegative roots of a degree <= 2 polynomial in quadrant q without locking the
    // global RealRoot memo when no root exists or the root is rational.
    static std::vector<RealRoot> fast_nonneg_roots(const Poly& p) {
        size_t len = p.size();  // ignoring trailing zeros, without a trimmed copy
        while (len > 0 && p[len - 1] == 0) --len;
        std::vector<RealRoot> out;
        if (len < 2) return out;
        if (len == 2) {
            const Rational r = -p[0] / p[1];
            if (r >= 0) out.emplace_back(r);
            return out;
        }
        // The roots t >= 0 directly (issue #148): nonneg_real_roots screens quadratics by the
        // sign of the discriminant in integers and Descartes' rule, and skips building the
        // negative roots that were filtered out here before. Same roots, in the same order.
        return RealRoot::nonneg_real_roots(p);
    }

    // The DSs: candidates from the events of cases (1) and (2), over the full turn.
    std::set<FDS> generate(int threads = 1) {
        const auto t_generate = std::chrono::steady_clock::now();
        if (generation_trace_) *generation_trace_ = GenerationTrace{};
        auto since = [](std::chrono::steady_clock::time_point t0) {
            return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        };
        const int t = std::max(1, threads);
        // Precompute symmetric horizontal alignments for all unordered pairs {u, v} (u < v):
        // each pair aligns horizontally in exactly two opposite charts (q0, t) and (q0+2, t),
        // with u strictly left of v in one and v strictly left of u in the other.
        std::vector<std::vector<Angle>> horiz_align(static_cast<size_t>(n_));
        std::vector<std::vector<std::pair<Angle, int>>> case1_pairs(static_cast<size_t>(n_));
        if (!reference_generation_) {
            for (int u = 0; u < n_; ++u) {
                const prs::Point& pu = P_.vertex(u);
                for (int v = u + 1; v < n_; ++v) {
                    const prs::Point& pv = P_.vertex(v);
                    const Rational dx = pv.x - pu.x, dy = pv.y - pu.y;
                    int q_uv = -1;
                    Rational rt;
                    if (dx != 0) {
                        const Rational t0 = dy / dx;
                        if (t0 >= 0) {
                            q_uv = dx > 0 ? 0 : 2;
                            rt = t0;
                        }
                    }
                    if (q_uv < 0 && dy != 0) {
                        const Rational t1 = -dx / dy;
                        if (t1 >= 0) {
                            q_uv = dy > 0 ? 1 : 3;
                            rt = t1;
                        }
                    }
                    if (q_uv >= 0) {
                        const RealRoot r(rt);
                        const Angle a_uv(q_uv, r);
                        const Angle a_vu((q_uv + 2) & 3, r);
                        horiz_align[static_cast<size_t>(u)].push_back(a_uv);
                        horiz_align[static_cast<size_t>(u)].push_back(a_vu);
                        horiz_align[static_cast<size_t>(v)].push_back(a_uv);
                        horiz_align[static_cast<size_t>(v)].push_back(a_vu);
                        case1_pairs[static_cast<size_t>(u)].emplace_back(a_uv, v);
                        case1_pairs[static_cast<size_t>(v)].emplace_back(a_vu, u);
                    }
                }
            }
        }
        // Leftward, rightward, and downward foot edges of every vertex (parallel across u).
        std::vector<Pieces> left(static_cast<size_t>(n_)), right(static_cast<size_t>(n_)),
            down_vertex(static_cast<size_t>(n_));
        {
            std::vector<Worker> workers(static_cast<size_t>(t));
            parallel_for(static_cast<size_t>(n_), t, [&](size_t ui, int w) {
                const WorkerScope scope(&workers[static_cast<size_t>(w)]);
                const int u = static_cast<int>(ui);
                const auto at = full_turn(reference_generation_ ? alignments(u) : std::move(horiz_align[ui]));
                left[ui].at = right[ui].at = at;
                left[ui].value.reserve(at.size());
                if (reference_generation_) right[ui].value.reserve(at.size());
                for (size_t i = 0; i < at.size(); ++i) {
                    const Angle s = gap_sample(at, i);
                    const Rational rt = s.t.rational_value();
                    left[ui].value.push_back(shoot_vertex(u, s.quadrant(), rt, Dir::MinusX));
                    if (reference_generation_) right[ui].value.push_back(shoot_vertex(u, s.quadrant(), rt, Dir::PlusX));
                }
                if (!reference_generation_) {
                    right[ui] = rotated(left[ui], 2);       // rightward = leftward, half a turn on
                    down_vertex[ui] = rotated(left[ui], 1); // downward = leftward, a quarter turn on
                } else {
                    std::vector<Angle> dv_at;
                    for (int ww = 0; ww < n_; ++ww)
                        if (ww != u)
                            for (int q = 0; q < 4; ++q)
                                for (auto& a : roots_in_quadrant(V(u, q).X - V(ww, q).X, q)) dv_at.push_back(a);
                    down_vertex[ui].at = full_turn(dv_at);
                    for (size_t i = 0; i < down_vertex[ui].at.size(); ++i) {
                        const Angle s = gap_sample(down_vertex[ui].at, i);
                        down_vertex[ui].value.push_back(shoot_vertex(u, s.quadrant(), s.t.rational_value(), Dir::MinusY));
                    }
                }
            });
            for (const auto& w : workers) merge_stats(stats_, w.stats);
        }
        // Downward rays from the feet: candidates (u, p) and the edge hit in each gap.
        struct DownList {
            Pieces down;
            std::vector<std::pair<Angle, int>> cand;  // (orientation, p)
        };
        // The alignment roots of each (foot edge, chart), solved once (issue #50): a foot edge
        // spans many consecutive gaps, and its polynomials do not depend on the gap. Each
        // entry: the roots (t >= 0) with their p (-1: e vertical, an event only), in the order
        // the per-gap loop produced them. Keyed by the chart modulo 2 and shared by u's
        // leftward and rightward passes (issue #149): half a turn on negates every local
        // coordinate, which leaves the alignment polynomial X.N - V(p).X * X.D unchanged (x_at
        // keeps X.N and negates X.D) and only negates the vertical one, so charts q and q + 2
        // have the same roots, and the rightward pass at q meets the leftward pass's foot
        // edges of q + 2.
        //
        // A root is exact, or (a quadratic with certified distinct real roots of known signs,
        // off collinear input) only a certified enclosure [lo, hi] of the idx-th real root of h,
        // made exact when a gap comparison needs it: most roots lie outside every gap of their
        // foot edge (g2-convex-n64-s0: 1,488 of 93,628 used).
        struct FootRoot {
            int p;  // -1: e vertical, an event only
            mutable std::optional<RealRoot> exact;
            Poly h;
            int idx = 0;
            double lo = 0, hi = 0;
            const RealRoot& get() const {
                if (!exact) exact = RealRoot::real_roots(h)[static_cast<size_t>(idx)];
                return *exact;
            }
        };
        using RootCache = std::map<std::pair<int, int>, std::vector<FootRoot>>;
        auto down_from = [&](int u, const Pieces& foot, RootCache& roots_of) {
            DownList D;
            std::vector<Angle> at = foot.at;
            auto solve = [&](int e, int qq) {
                std::vector<FootRoot> out;
                // The foot: on the horizontal line through u and the line of e.
                const Frac X = fdetail::x_at(V(e, qq), V(P_.next(e), qq), frac(V(u, qq).Y));
                for (int p = 0; p < n_; ++p) {
                    if (p == u || p == e || p == P_.next(e)) continue;
                    // A root puts p straight below or above the foot, which is level with u:
                    // the foot sees u and p at a right angle, so it is on the circle with
                    // diameter up (Thales). The roots are used only where the foot is on the
                    // closed edge e, so p is skipped if e's box misses that disk.
                    if (!reference_generation_ &&
                        !thales_.edge_meets_disk(e, P_.next(e), u, p))
                        continue;
                    const Poly h = trim((X.N - V(p, qq).X * X.D));
                    if (reference_generation_) {
                        for (auto& r : roots_in_quadrant(h, qq)) out.push_back({p, std::move(r.t)});
                    } else if (double lo[2], hi[2]; !has_collinear_ && quadratic_root_enclosures(h, lo, hi)) {
                        for (int k = 0; k < 2; ++k)
                            // The sign is certified, and hi is rounded up: hi > 0 exactly when the root is
                            // positive (lo rounds to 0 for a root below the least double; PR #182 review).
                            if (hi[k] > 0) out.push_back({p, std::nullopt, h, k, lo[k], hi[k]});  // else negative
                    } else {
                        for (auto& r : fast_nonneg_roots(h)) out.push_back({p, std::move(r)});
                    }
                }
                // Where e is vertical, the downward ray from the foot runs along e into its
                // endpoint: an event too (not a candidate), so that no sample falls there.
                const Poly vert = trim(V(P_.next(e), qq).X - V(e, qq).X);
                if (reference_generation_) {
                    for (auto& r : roots_in_quadrant(vert, qq)) out.push_back({-1, std::move(r.t)});
                } else {
                    for (auto& r : fast_nonneg_roots(vert)) out.push_back({-1, std::move(r)});
                }
                return out;
            };
            const RealRoot zero_root(Rational(0));
            for (size_t i = 0; i < foot.at.size(); ++i) {
                const int e = foot.value[i];
                if (e < 0) continue;
                const Angle a = foot.at[i];
                const Angle b = i + 1 < foot.at.size() ? foot.at[i + 1] : foot.at[0].shifted(1);
                for (int q = a.q; q <= b.q; ++q) {
                    if (q == b.q && b.t == zero_root && !reference_generation_ && !has_collinear_)
                        continue;  // an empty slice: no t >= 0 is below b
                    const int qq = ((q % 4) + 4) % 4;
                    std::vector<FootRoot> fresh;
                    const std::vector<FootRoot>* rs;
                    if (reference_generation_) {
                        fresh = solve(e, qq);
                        rs = &fresh;
                    } else {
                        auto it = roots_of.find({e, qq & 1});
                        if (it == roots_of.end()) it = roots_of.emplace(std::make_pair(e, qq & 1), solve(e, qq)).first;
                        rs = &it->second;
                    }
                    // Certified enclosures of a.t and b.t, for the comparisons with enclosed roots.
                    double alo = 0, ahi = 0, blo = 0, bhi = 0;
                    bool have_a = false, have_b = false;
                    for (const FootRoot& fr : *rs) {
                        const int p = fr.p;
                        if (!fr.exact) {
                            // c = (q, root) against a and b: by the quadrant, else by the
                            // enclosures; 2 if undecided.
                            int ca = q < a.q ? -1 : q > a.q ? 1 : 2, cb = q < b.q ? -1 : q > b.q ? 1 : 2;
                            if (ca == 2) {
                                if (!have_a) enclose(a.t, alo, ahi), have_a = true;
                                ca = fr.lo > ahi ? 1 : fr.hi < alo ? -1 : 2;
                            }
                            if (ca == -1) continue;  // c < a
                            if (cb == 2) {
                                if (!have_b) enclose(b.t, blo, bhi), have_b = true;
                                cb = fr.lo > bhi ? 1 : fr.hi < blo ? -1 : 2;
                            }
                            if (cb == 1) continue;  // c > b
                            if (ca == 1 && cb == -1) {  // a < c < b
                                const RealRoot& rt = fr.get();
                                if (p >= 0) D.cand.push_back({Angle(qq, rt), p});
                                at.push_back(Angle(qq, rt));
                                continue;
                            }
                        }
                        const RealRoot& rt = fr.get();  // exact (made so if undecided)
                        const Angle c(q, rt);
                        if (a < c && c < b) {
                            if (p >= 0) D.cand.push_back({Angle(qq, rt), p});
                            at.push_back(Angle(qq, rt));
                        } else if (has_collinear_ && p >= 0 && !(c < a) && !(b < c)) {
                            // On collinear inputs a case-(2) alignment can coincide with a
                            // horizontal alignment of u (a or b); keep it as a candidate.
                            D.cand.push_back({Angle(qq, rt), p});
                        }
                    }
                }
            }
            if (has_collinear_) {
                std::sort(D.cand.begin(), D.cand.end());
                D.cand.erase(std::unique(D.cand.begin(), D.cand.end()), D.cand.end());
            }
            D.down.at = full_turn(at);
            D.down.value.reserve(D.down.at.size());
            for (size_t i = 0; i < D.down.at.size(); ++i) {
                const Angle s = gap_sample(D.down.at, i);
                const int q = s.quadrant();
                const Rational rt = s.t.rational_value();
                const int e = foot.value_after(D.down.at[i]);
                if (e < 0) {
                    D.down.value.push_back(-1);
                    continue;
                }
                const Rational Y = local_y_at(u, q, rt);
                const Rational e1x = local_x_at(e, q, rt), e1y = local_y_at(e, q, rt),
                               e2x = local_x_at(P_.next(e), q, rt), e2y = local_y_at(P_.next(e), q, rt);
                const Rational X = e1x + (Y - e1y) * (e2x - e1x) / (e2y - e1y);
                if (reference_generation_) {
                    D.down.value.push_back(shoot_point(world_of(X, Y, q, rt), q, rt, Dir::MinusY));
                } else {
                    D.down.value.push_back(shoot_down_from_edge(e, e1x, e2x, X, Y, q, rt));
                }
            }
            st().case2_candidates += static_cast<long>(D.cand.size());
            return D;
        };
        std::vector<DownList> down_left(static_cast<size_t>(n_)), down_right(static_cast<size_t>(n_));
        {
            std::vector<Worker> workers(static_cast<size_t>(t));
            parallel_for(static_cast<size_t>(n_), t, [&](size_t ui, int w) {
                const WorkerScope scope(&workers[static_cast<size_t>(w)]);
                const int u = static_cast<int>(ui);
                RootCache roots_of;  // both passes of u (unused by the reference generator)
                down_left[ui] = down_from(u, left[ui], roots_of);
                down_right[ui] = down_from(u, right[ui], roots_of);
            });
            for (const auto& w : workers) merge_stats(stats_, w.stats);
        }
        if (generation_trace_) {
            for (int u = 0; u < n_; ++u) {
                for (const auto& [a, p] : down_left[static_cast<size_t>(u)].cand)
                    generation_trace_->case2_candidates.push_back({false, a, u, p});
                for (const auto& [a, p] : down_right[static_cast<size_t>(u)].cand)
                    generation_trace_->case2_candidates.push_back({true, a, u, p});
            }
        }
        // The corner reached from u by its leftward (or rightward) ray just before a: the
        // edge holding it and the edge hit by the downward ray from it. If the ray leaves P
        // at once, the corner is u itself, on either edge at u.
        auto corner = [&](int u, bool leftward, const Angle& a, bool after = false) {
            std::vector<std::pair<int, int>> out;
            auto pick = [&](const Pieces& f) { return after ? f.value_after(a) : f.value_before(a); };
            const int e = pick(leftward ? left[static_cast<size_t>(u)] : right[static_cast<size_t>(u)]);
            if (e >= 0) out.push_back({e, pick((leftward ? down_left[static_cast<size_t>(u)] : down_right[static_cast<size_t>(u)]).down)});
            // The corner at u itself, on either edge at u: on one side of the event the
            // chord near u ends on an edge at u (always, if the ray leaves P at once).
            const int d = pick(down_vertex[static_cast<size_t>(u)]);
            if (d >= 0) {
                out.push_back({P_.prev(u), d});
                out.push_back({u, d});
            } else {
                // The downward ray leaves P at once: near the event the side below the
                // corner is a short chord at u, from one edge at u to the other.
                out.push_back({P_.prev(u), u});
                out.push_back({u, P_.prev(u)});
            }
            return out;
        };
        auto incident = [&](int e, int p) { return e >= 0 && (e == p || P_.next(e) == p); };
        const auto side_flags = sides();
        std::vector<std::set<FDS>> per_u_found(static_cast<size_t>(n_));
        std::vector<std::vector<GenerationTrace::Case1Event>> per_u_c1(generation_trace_ ? static_cast<size_t>(n_) : 0);
        std::vector<std::vector<GenerationTrace::Case2Event>> per_u_c2(generation_trace_ ? static_cast<size_t>(n_) : 0);
        {
            std::vector<Worker> workers(static_cast<size_t>(t));
            parallel_for(static_cast<size_t>(n_), t, [&](size_t ui, int w) {
                const WorkerScope scope(&workers[static_cast<size_t>(w)]);
                const int u = static_cast<int>(ui);
                auto& local_found = per_u_found[ui];
                auto add_f1 = [&](int e1, int e2, int el) {
                    if (e1 < 0 || e2 < 0 || el < 0 || e1 == e2 || e1 == el || e2 == el) return;
                    for (auto s : {FDS::Mid, FDS::EndA, FDS::EndB, FDS::ElA, FDS::ElB, FDS::E2A, FDS::E2B})
                        local_found.insert(canonical(FDS{e1, e2, el, -1, s}));
                };
                auto add_f2 = [&](int e1, int e2, int el, int er) {
                    if (e1 < 0 || e2 < 0 || el < 0 || er < 0) return;
                    if (e1 == e2 || e1 == el || e1 == er || e2 == el || e2 == er || el == er) return;
                    local_found.insert(FDS{e1, e2, el, er, FDS::Fixed});
                };
                auto emit_case1 = [&](const Angle& a, int v) {
                    ++st().case1_candidates;
                    // The segment uv is in P: the rightward ray from u reaches v on one side
                    // of the event, or uv is an edge of P (the edge turns horizontal). On
                    // collinear inputs an intermediate collinear vertex can intercept the
                    // perturbed rays on both sides, so fall back to an exact ray shot.
                    const bool edge = P_.next(u) == v || P_.next(v) == u;
                    if (!edge && !incident(right[ui].value_before(a), v) && !incident(right[ui].value_after(a), v)) {
                        if (!has_collinear_) return;
                        const prs::Point duv(P_.vertex(v).x - P_.vertex(u).x, P_.vertex(v).y - P_.vertex(u).y);
                        if (R_.shoot_from_vertex(P_.input_index(u), duv).t < Rational(1)) return;
                    }
                    ++st().case1_events;
                    if (generation_trace_) per_u_c1[ui].push_back({a, u, v});
                    for (bool after : side_flags)
                        for (const auto& [e1, el] : corner(u, true, a, after))
                            for (const auto& [e2, er] : corner(v, false, a, after)) {
                                add_f1(e1, e2, el);  // middle corner top-left
                                add_f1(e2, er, e1);  // middle corner top-right, a quarter turn back
                                add_f2(e1, e2, el, er);
                            }
                };
                // Case (1): u and v aligned horizontally, u left of v, the segment uv in P.
                if (reference_generation_) {
                    for (int v = 0; v < n_; ++v) {
                        if (u == v) continue;
                        for (int q = 0; q < 4; ++q)
                            for (auto& a : roots_in_quadrant(V(u, q).Y - V(v, q).Y, q)) {
                                if (sign_at(V(v, q).X - V(u, q).X, a.t) <= 0) continue;
                                emit_case1(a, v);
                            }
                    }
                } else {
                    for (const auto& [a, v] : case1_pairs[ui]) emit_case1(a, v);
                }
                // Case (2): delta-bar(eta-bar(u)) meets p.
                for (const auto& [a, p] : down_left[ui].cand) {
                    const auto& D = down_left[ui].down;
                    const int before = D.value_before(a), after = D.value_after(a);
                    if (!incident(before, p) && !incident(after, p)) {
                        if (!has_collinear_) continue;
                        auto down_reaches = [&](int e1) {
                            if (e1 < 0) return false;
                            const int q = a.quadrant();
                            const LocalLin &E1 = V(e1, q), &E2 = V(P_.next(e1), q), &U = V(u, q), &Vp = V(p, q);
                            if (sign_at(trim(E2.Y - E1.Y), a.t) == 0) return false;
                            const FieldValue Uy = value_at(U.Y, a.t), Py = value_at(Vp.Y, a.t);
                            if (sgn(Uy - Py) <= 0) return false;
                            const Frac fx_f = fdetail::reduce(fdetail::x_at(E1, E2, fdetail::lin(U.Y)));
                            if (sign_at(fx_f.D, a.t) == 0) return false;
                            const FieldValue fx = value_at(fx_f, a.t);
                            if (sgn(fx - value_at(Vp.X, a.t)) != 0) return false;
                            const FieldValue e1x = value_at(E1.X, a.t), e1y = value_at(E1.Y, a.t),
                                             e2x = value_at(E2.X, a.t), e2y = value_at(E2.Y, a.t);
                            if (sgn((fx - e1x) * (e2x - e1x) + (Uy - e1y) * (e2y - e1y)) < 0 ||
                                sgn((fx - e2x) * (e1x - e2x) + (Uy - e2y) * (e1y - e2y)) < 0)
                                return false;
                            const FieldValue tf = FieldValue::generator(a.t), s = FieldValue(1) + tf * tf;
                            FieldValue wx = (fx - tf * Uy) / s, wy = (Uy + tf * fx) / s;
                            for (int k = 0; k < q; ++k) {
                                FieldValue nx = -wy;
                                wy = wx;
                                wx = nx;
                            }
                            const prs::Point& pv = P_.vertex(p);
                            return FR_.shoot_from_edge(P_.input_edge(e1), wx, wy,
                                                       FieldValue(pv.x) - wx, FieldValue(pv.y) - wy)
                                .reaches(FieldValue(1));
                        };
                        if (!down_reaches(left[ui].value_before(a)) && !down_reaches(left[ui].value_after(a))) continue;
                    }
                    ++st().case2_events;
                    if (generation_trace_) per_u_c2[ui].push_back({a, u, p});
                    for (bool aft : side_flags) {
                        const int e1 = aft ? left[ui].value_after(a) : left[ui].value_before(a), el = aft ? after : before;
                        for (const auto& [e2, er] : corner(u, false, a, aft)) {
                            add_f1(e1, e2, el);
                            add_f2(e1, e2, el, er);
                            for (const auto& pr : corner(p, false, a, aft)) add_f2(e1, e2, el, pr.first);
                        }
                    }
                }
            });
            for (const auto& w : workers) merge_stats(stats_, w.stats);
        }
        std::set<FDS> found;
        for (size_t ui = 0; ui < static_cast<size_t>(n_); ++ui) {
            found.merge(per_u_found[ui]);
            if (generation_trace_) {
                for (auto& e : per_u_c1[ui]) generation_trace_->case1_events.push_back(std::move(e));
                for (auto& e : per_u_c2[ui]) generation_trace_->case2_events.push_back(std::move(e));
            }
        }
        stats_.ds = static_cast<long>(found.size());
        if (generation_trace_) generation_trace_->ds = found;
        stats_.generate_seconds += since(t_generate);
        return found;
    }

   public:
    // A DS with its bound (squared area) and its chart bounds, as run() stages them (issue #49).
    // dropped: Kept if it survives, else the stage that put it below the floor.
    // diagonal_disjoint: cached result of diagonal_sums_disjoint(Z) carried through staging and
    // evaluation (issue #52).
    struct Bounded {
        enum DropStage { Kept = 0, Diagonal = 1, Distance = 2, Triangle = 3, Charts = 4 };
        Rational bound;
        FDS Z;
        std::array<Rational, 4> charts;
        DropStage dropped = Kept;
        bool diagonal_disjoint = false;
    };
    // A worker's cache of the bound terms, by edges: they depend on P's vertices only, and many
    // DSs share their edge pairs (issue #49).
    struct BoundCache {
        std::map<std::tuple<int, int, int, int>, Rational> far;
        std::map<std::tuple<int, int, int, int, int, int>, Rational> tri;
        std::map<std::tuple<int, int, int, int, int>, Rational> extent;
    };
    // Where a corner can be: the two endpoints of its edge, or one vertex twice. F1's
    // top-left corner is pinned to an end of e1 for EndA and EndB (issue #52), so its
    // bounds use that vertex, not the whole edge.
    struct Ends {
        int a, b;
    };
    Ends edge_ends(int e) const { return {e, P_.next(e)}; }
    Ends top_left(const FDS& Z) const {
        if (!Z.f2() && Z.shape == FDS::EndA) return {Z.e1, Z.e1};
        if (!Z.f2() && Z.shape == FDS::EndB) return {P_.next(Z.e1), P_.next(Z.e1)};
        return edge_ends(Z.e1);
    }
    // Likewise the bottom-left corner of ElA and ElB, and the top-right of E2A and E2B (F12).
    Ends bottom_left(const FDS& Z) const {
        if (Z.pinned_left()) {
            const int w = Z.shape == FDS::ElA ? Z.el : P_.next(Z.el);
            return {w, w};
        }
        return edge_ends(Z.el);
    }
    Ends top_right(const FDS& Z) const {
        if (Z.pinned_right()) {
            const int w = Z.shape == FDS::E2A ? Z.e2 : P_.next(Z.e2);
            return {w, w};
        }
        return edge_ends(Z.e2);
    }
    // F2 (issue #52): the corners satisfy TL + BR = TR + BL, each on its closed edge. If the
    // two sums' x ranges, or y ranges, are disjoint (closed intervals; touching is kept), no
    // rectangle exists.
    bool diagonal_sums_disjoint(const FDS& Z) const {
        if (!Z.f2()) return false;
        auto range = [&](int e, int f, bool x) {
            Rational lo = 0, hi = 0;
            bool first = true;
            for (int a : {e, P_.next(e)})
                for (int b : {f, P_.next(f)}) {
                    const Rational v = x ? Rational(P_.vertex(a).x + P_.vertex(b).x) : Rational(P_.vertex(a).y + P_.vertex(b).y);
                    if (first || v < lo) lo = v;
                    if (first || v > hi) hi = v;
                    first = false;
                }
            return std::make_pair(lo, hi);
        };
        for (bool x : {true, false}) {
            const auto [l1, h1] = range(Z.e1, Z.er, x);  // TL + BR
            const auto [l2, h2] = range(Z.e2, Z.el, x);  // TR + BL
            if (h1 < l2 || h2 < l1) return true;
        }
        return false;
    }
    // The largest squared distance between points of e and f (edges or pinned vertices: at
    // their endpoints).
    Rational far_sq(int e, int f, BoundCache* c = nullptr) const { return far_sq(edge_ends(e), edge_ends(f), c); }
    Rational far_sq(Ends e, Ends f, BoundCache* c = nullptr) const {
        if (std::tie(e.a, e.b) > std::tie(f.a, f.b)) std::swap(e, f);
        if (c)
            if (const auto it = c->far.find({e.a, e.b, f.a, f.b}); it != c->far.end()) return it->second;
        Rational m = 0;
        for (int a : {e.a, e.b})
            for (int b : {f.a, f.b}) {
                const prs::Point &A = P_.vertex(a), &B = P_.vertex(b);
                const Rational d = (A.x - B.x) * (A.x - B.x) + (A.y - B.y) * (A.y - B.y);
                if (d > m) m = d;
            }
        if (c) c->far.emplace(std::make_tuple(e.a, e.b, f.a, f.b), m);
        return m;
    }
    // With corner c between corners a and b (c the right angle), the area is |cross(a - c,
    // b - c)|: affine in each corner along its edge, so its absolute value is largest at
    // endpoints of the three edges. Symmetric in ea and eb.
    Rational tri_sq(int ec, int ea, int eb, BoundCache* cache = nullptr) const {
        return tri_sq(edge_ends(ec), edge_ends(ea), edge_ends(eb), cache);
    }
    Rational tri_sq(Ends ec, Ends ea, Ends eb, BoundCache* cache = nullptr) const {
        if (std::tie(ea.a, ea.b) > std::tie(eb.a, eb.b)) std::swap(ea, eb);
        if (cache)
            if (const auto it = cache->tri.find({ec.a, ec.b, ea.a, ea.b, eb.a, eb.b}); it != cache->tri.end()) return it->second;
        Rational m = 0;
        for (int c : {ec.a, ec.b})
            for (int a : {ea.a, ea.b})
                for (int b : {eb.a, eb.b}) {
                    const prs::Point &C = P_.vertex(c), &A = P_.vertex(a), &B = P_.vertex(b);
                    const Rational x = (A.x - C.x) * (B.y - C.y) - (A.y - C.y) * (B.x - C.x);
                    if (x * x > m) m = x * x;
                }
        if (cache) {
            if (cache->tri.size() >= 4096) cache->tri.clear();
            cache->tri.emplace(std::make_tuple(ec.a, ec.b, ea.a, ea.b, eb.a, eb.b), m);
        }
        return m;
    }
    // Largest squared positive extent of (points of f) - (points of e) along the axis
    // directions from k to k + 1 quarter turns, or -1 if never positive.
    Rational extent_sq(Ends e, Ends f, int k, BoundCache* cache = nullptr) const {
        static const int ax[4][2] = {{1, 0}, {0, 1}, {-1, 0}, {0, -1}};  // u at q pi / 2, ...
        k = ((k % 4) + 4) % 4;
        if (cache)
            if (const auto it = cache->extent.find({e.a, e.b, f.a, f.b, k}); it != cache->extent.end()) return it->second;
        const int* u0 = ax[k];
        const int* u1 = ax[(k + 1) % 4];
        Rational m = -1;
        for (int a : {e.a, e.b})
            for (int b : {f.a, f.b}) {
                const prs::Point &A = P_.vertex(a), &B = P_.vertex(b);
                const Rational dx = B.x - A.x, dy = B.y - A.y;
                const Rational p0 = dx * u0[0] + dy * u0[1], p1 = dx * u1[0] + dy * u1[1];
                Rational v;  // squared largest positive projection, or -1
                if (p0 >= 0 && p1 >= 0) v = dx * dx + dy * dy;
                else if (p0 > 0 || p1 > 0) v = p0 > p1 ? p0 * p0 : p1 * p1;
                else v = -1;
                if (v > m) m = v;
            }
        if (cache) cache->extent.emplace(std::make_tuple(e.a, e.b, f.a, f.b, k), m);
        return m;
    }
    // The staged bound of one DS (see run()): stops at the first stage strictly below floor_sq.
    void stage_bounds(Bounded& b, const FieldValue& floor_sq, BoundCache& cache) const {
        const FDS& Z = b.Z;
        auto below = [&](const Rational& x) { return sgn(FieldValue(x) - floor_sq) < 0; };
        b.diagonal_disjoint = diagonal_sums_disjoint(Z);
        if (b.diagonal_disjoint) {  // no rectangle at all (issue #52): bound 0, in every chart
            b.bound = 0;
            b.charts.fill(Rational(0));
            if (below(b.bound)) b.dropped = Bounded::Diagonal;
            return;
        }
        const Ends tl = top_left(Z), e2 = top_right(Z), el = bottom_left(Z);
        Rational w = far_sq(tl, e2, &cache), h = far_sq(tl, el, &cache);
        if (Z.f2()) {
            w = std::min(w, far_sq(Z.el, Z.er, &cache));
            h = std::min(h, far_sq(Z.e2, Z.er, &cache));
        }
        Rational bound = w * h;
        if (below(bound)) {
            b.dropped = Bounded::Distance;
            return;
        }
        bound = std::min(bound, tri_sq(tl, e2, el, &cache));
        if (Z.f2()) {
            bound = std::min(bound, tri_sq(Z.e2, Z.e1, Z.er, &cache));
            bound = std::min(bound, tri_sq(Z.er, Z.e2, Z.el, &cache));
            bound = std::min(bound, tri_sq(Z.el, Z.er, Z.e1, &cache));
        }
        if (below(bound)) {
            b.dropped = Bounded::Triangle;
            return;
        }
        Rational charts = 0;
        for (int q = 0; q < 4; ++q) {
            b.charts[static_cast<size_t>(q)] = chart_bound_sq(Z, q, &cache, true);
            charts = std::max(charts, b.charts[static_cast<size_t>(q)]);
        }
        bound = std::min(bound, charts);
        if (below(bound)) {
            b.dropped = Bounded::Charts;
            return;
        }
        b.bound = bound;
    }
    // An upper bound on the squared area of every rectangle of Z oriented in chart q, theta in
    // [q pi/2, (q + 1) pi/2], in rationals; 0 if no such rectangle has a positive width and
    // height. The width is (TR - TL) . u(theta) and the height (TL - BL) . v(theta), with u, v
    // the unit directions of the local axes. For a vector d, the largest d . u over the
    // quarter turn is |d| if d's direction is in it, else the larger value at its ends (where
    // u is an axis vector); and over the corners' edges the largest value is at endpoints.
    // F2 also bounds the width by the bottom side (BR - BL) and the height by the right side
    // (TR - BR).
    Rational chart_bound_sq(const FDS& Z, int q, BoundCache* cache = nullptr, bool diagonal_checked = false) const {
        if (!diagonal_checked && diagonal_sums_disjoint(Z)) return 0;  // no rectangle of Z at all (issue #52)
        if (!pin_fits(Z, q)) return 0;  // reading F12
        const Ends tl = top_left(Z);
        Rational w = extent_sq(tl, top_right(Z), q, cache), h = extent_sq(bottom_left(Z), tl, q + 1, cache);  // TR - TL along u; TL - BL along v
        if (Z.f2()) {
            w = std::min(w, extent_sq(edge_ends(Z.el), edge_ends(Z.er), q, cache));      // BR - BL along u
            h = std::min(h, extent_sq(edge_ends(Z.er), edge_ends(Z.e2), q + 1, cache));  // TR - BR along v
        }
        if (w < 0 || h < 0) return 0;
        return w * h;
    }
    // An upper bound on the squared area of every rectangle of Z, at any orientation, in
    // rationals. The top side joins the corners on e1 and e2, so the width is at most the
    // largest distance between points of e1 and e2, which is attained at endpoints. Likewise
    // the height and e1, el; for F2 also the bottom side (el, er) and the right side (e2, er).
    Rational area_bound_sq(const FDS& Z) const {
        if (diagonal_sums_disjoint(Z)) return 0;  // issue #52
        const Ends tl = top_left(Z);
        Rational w = far_sq(tl, top_right(Z)), h = far_sq(tl, bottom_left(Z));
        if (Z.f2()) {
            w = std::min(w, far_sq(Z.el, Z.er));
            h = std::min(h, far_sq(Z.e2, Z.er));
        }
        Rational bound = w * h;
        bound = std::min(bound, tri_sq(tl, top_right(Z), bottom_left(Z)));  // top-left corner between TR and BL
        if (Z.f2()) {
            bound = std::min(bound, tri_sq(Z.e2, Z.e1, Z.er));  // top-right
            bound = std::min(bound, tri_sq(Z.er, Z.e2, Z.el));  // bottom-right
            bound = std::min(bound, tri_sq(Z.el, Z.er, Z.e1));  // bottom-left
        }
        // Every orientation is in one of the four charts.
        Rational charts = 0;
        for (int q = 0; q < 4; ++q) charts = std::max(charts, chart_bound_sq(Z, q, nullptr, true));
        return std::min(bound, charts);
    }
    const Stats& stats() const { return stats_; }
    // Tests (issue #49): the number of DSs whose staged bound (floor 0, so nothing is dropped)
    // or chart bounds differ from area_bound_sq and chart_bound_sq computed without caches.
    long staged_bound_mismatches() {
        const std::set<FDS> found = generate();
        BoundCache cache;
        const FieldValue zero(0);
        long bad = 0;
        for (const FDS& Z : found) {
            Bounded b{Rational(0), Z, {}, Bounded::Kept, false};
            stage_bounds(b, zero, cache);
            bool same = b.dropped == Bounded::Kept && b.bound == area_bound_sq(Z) &&
                        b.diagonal_disjoint == diagonal_sums_disjoint(Z);
            for (int q = 0; q < 4; ++q) same = same && b.charts[static_cast<size_t>(q)] == chart_bound_sq(Z, q);
            bad += !same;
        }
        return bad;
    }
    // Experiment: also take the DSs just after each event (CHOI_F_BOTH_SIDES=1).
    static std::vector<bool> sides() {
        static const bool both = std::getenv("CHOI_F_BOTH_SIDES") != nullptr;
        return both ? std::vector<bool>{false, true} : std::vector<bool>{false};
    }
    const prs::SimplePolygon& polygon() const { return P_; }

   private:
    // Per-thread evaluation state (run_parallel): each worker counts and caches into its own.
    struct Worker {
        Stats stats;
        std::map<std::pair<FDS, int>, Rect> rect_cache;
    };
    static inline thread_local Worker* worker_ = nullptr;
    struct WorkerScope {
        explicit WorkerScope(Worker* w) : saved_(worker_) { worker_ = w; }
        ~WorkerScope() { worker_ = saved_; }
        Worker* saved_;
    };
    Stats& st() const { return worker_ ? worker_->stats : stats_; }
    static void merge_stats(Stats& a, const Stats& b) {
        a.case1_candidates += b.case1_candidates, a.case1_events += b.case1_events;
        a.case2_candidates += b.case2_candidates, a.case2_events += b.case2_events;
        a.shots += b.shots, a.ds += b.ds, a.evaluated += b.evaluated, a.pruned += b.pruned;
        a.feasibility_checks += b.feasibility_checks, a.feasibility_shots += b.feasibility_shots;
        a.feasibility_faces += b.feasibility_faces, a.scan_disagreements += b.scan_disagreements;
        a.arb_filter_rejections += b.arb_filter_rejections, a.arb_filter_disagreements += b.arb_filter_disagreements;
        a.diagonal_skips += b.diagonal_skips;
        a.feasibility_max_faces = std::max(a.feasibility_max_faces, b.feasibility_max_faces);
    }
    // The best-first loop of run() on several threads. Item i is order[i]; its candidates are
    // stored under i and concatenated in order, so the result's order is the serial loop's.
    std::vector<FCandidate> run_parallel(const std::vector<Bounded>& order, const RealRoot& lower, int threads) {
        Incumbent incumbent;
        incumbent.offer(lower);
        const int t = std::max(1, threads);
        std::vector<Worker> workers(static_cast<size_t>(t));
        struct View {  // a worker's copy of the running best, and its square
            std::optional<RealRoot> best;
            unsigned seen = 0;
            std::optional<FieldValue> best_sq;
        };
        std::vector<View> views(static_cast<size_t>(t));
        std::vector<std::vector<FCandidate>> found(order.size());
        std::vector<char> evaluated(order.size(), 0);
        parallel_for(order.size(), t, [&](size_t i, int w) {
            const WorkerScope scope(&workers[static_cast<size_t>(w)]);
            View& v = views[static_cast<size_t>(w)];
            const unsigned before = v.seen;
            incumbent.refresh(v.best, v.seen);
            if (!v.best_sq || v.seen != before) v.best_sq = FieldValue::generator(*v.best) * FieldValue::generator(*v.best);
            const Bounded& b = order[i];
            if (sgn(FieldValue(b.bound) - *v.best_sq) < 0) return;  // as the serial loop's stop
            evaluated[i] = 1;
            const RealRoot above = *v.best;
            found[i] = evaluate(b.Z, nullptr, &above, &b.charts, b.diagonal_disjoint);
            for (const auto& c : found[i])
                if (c.area > *v.best) incumbent.offer(c.area);
        });
        std::vector<FCandidate> out;
        for (auto& f : found)
            for (auto& c : f) out.push_back(std::move(c));
        for (const auto& w : workers) merge_stats(stats_, w.stats);
        const long e = static_cast<long>(std::count(evaluated.begin(), evaluated.end(), 1));
        stats_.evaluated += e;
        stats_.pruned += static_cast<long>(order.size()) - e;
        return out;
    }

    const prs::RayShooter& R_;
    prs::FieldRayShooter<FieldValue> FR_;
    prs::FieldRayShooter<Rational> FR_rat_;
    prs::MeshWalker<ArbFilterFT> walker_arb_;
    const prs::SimplePolygon& P_;
    int n_;
    bool convex_;
    bool has_collinear_ = false;
    ThalesScreen thales_;
    std::vector<std::array<LocalLin, 4>> V_;
    std::vector<std::array<fdetail::QLocalLin, 4>> Vq_;
    mutable Stats stats_;
    bool cross_check_ = false;
    bool reference_generation_ = false;
    GenerationTrace* generation_trace_ = nullptr;
    mutable std::map<std::pair<FDS, int>, Rect> rect_cache_;
    std::optional<std::set<FDS>> prepared_;
    std::vector<char> reached_edges_;  // empty: keep every set
};

}  // namespace choi
