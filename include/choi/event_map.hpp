// The event map of Section 4.2 (Lemma 11): V(p) for every vertex, C(p, q) and L(p, e).
//
// - V(p): the visibility polygon of vertex p (Joe and Simpson, pedestrian-ray-shooting
//   visibility.hpp), with its vertices sorted by the orientations at which the leftward
//   and the downward ray from p meet them ("V(p) sorted in angular order").
// - C(a, b): for an ordered pair of vertices, one of them reflex, the vertices and the
//   edge pieces of the boundary of V(a) and V(b) inside the disk D(ab), sorted by the
//   orientation at which the step (a, b) meets them. A vertex v is met when eta(b) meets
//   v; an edge piece is met when the hinge (a_x, b_y), which runs on the boundary of
//   D(ab), crosses it. The paper sorts C(p, q) "in angular order with respect to p and
//   q": one order per role of p, which is the two lists C(p, q) and C(q, p) here.
// - L(p, e): for a reflex vertex p and an edge e, the orientations at which
//   delta(eta-bar(p)) or eta(delta-bar(p)) meets a vertex t while that foot is on e. The
//   foot is then a point of e on the boundary of D(tp) (the paper's construction), i.e.
//   the corner (t_x, p_y) or (p_x, t_y) lies on e.
//
// Size O(kn^2); construction O(kn^2 log n) up to the cost of exact roots.
#pragma once

#include "choi/general_position.hpp"
#include "choi/parallel.hpp"
#include "choi/rotation.hpp"
#include "prs/ray_shooter.hpp"
#include "prs/visibility.hpp"

#include <array>
#include <map>
#include <memory>
#include <optional>

namespace choi {

class EventMap {
   public:
    struct DirEntry {  // a vertex of V(p) met by a ray from p
        Angle th;
        int v;
    };
    struct CEntry {
        Angle th;
        int vertex = -1;  // eta(b) meets this vertex, or
        int edge = -1;    // the hinge (a_x, b_y) crosses this edge
    };
    struct LEntry {
        Angle th;
        int t;
        bool left_foot;  // delta(eta-bar(p)) meets t (else eta(delta-bar(p)) meets t)
    };

    // threads: build on that many threads (parallel.hpp). The map is the same for every value:
    // each vertex's (or vertex pair's) entries are computed independently and stored in place.
    // collinear_input: optional precomputed result of collinear_triple(P).has_value(), shared
    // across all MaintainedStaircases built on this map.
    // existing_rs: optional prebuilt prs::RayShooter for P (must outlive EventMap), avoiding
    // duplicate RayShooter construction in largest_all() / largest_rectangles_by_type_all().
    explicit EventMap(const prs::SimplePolygon& P, int threads = 1, std::optional<bool> collinear_input = std::nullopt,
                      const prs::RayShooter* existing_rs = nullptr)
        : P_(P),
          n_(P.size()),
          threads_(std::max(1, threads)),
          has_collinear_triple_(collinear_input ? *collinear_input : collinear_triple(P).has_value()) {
        if (existing_rs) {
            rs_ptr_ = existing_rs;
        } else {
            prs::Options opt;
            opt.check_simple = false;
            rs_ = std::make_unique<prs::RayShooter>(P.vertices(), opt);
            rs_ptr_ = rs_.get();
        }
        build_visibility();
        build_C();
        build_L();
    }

    const prs::SimplePolygon& polygon() const { return P_; }
    bool has_collinear_triple() const { return has_collinear_triple_; }
    const prs::VisibilityPolygon& V(int p) const { return V_[p]; }
    bool sees_vertex(int p, int v) const { return vis_[p][v] != 0; }
    // Vertices of V(p) met by the leftward / downward ray from p, sorted by orientation.
    const std::vector<DirEntry>& met_leftward(int p) const { return left_[p]; }
    const std::vector<DirEntry>& met_downward(int p) const { return down_[p]; }
    // C(a, b), or an empty list when neither a nor b is reflex (not in the paper's map).
    const std::vector<CEntry>& C(int a, int b) const {
        static const std::vector<CEntry> none;
        auto it = C_.find(static_cast<long>(a) * n_ + b);
        return it == C_.end() ? none : it->second;
    }
    // L(p, e), split by kind: delta(eta-bar(p)) meets t / eta(delta-bar(p)) meets t.
    const std::vector<LEntry>& L_left(int p, int e) const { return L_[p][e][0]; }
    const std::vector<LEntry>& L_down(int p, int e) const { return L_[p][e][1]; }
    // Edges with a visible piece from p.
    const std::vector<int>& visible_edges(int p) const { return vis_edges_[p]; }
    // The point x on edge e (local coordinates at angle a) lies in a piece of e visible from p.
    bool sees_point_on_edge(int p, int e, const LocalValue& x, const Angle& a) const {
        for (const auto& [s, f] : pieces_[p][e])
            if (on_closed_segment(local_at(s, a), local_at(f, a), x)) return true;
        return false;
    }
    // The edge hit just after orientation th by the ray from vertex p in local direction d
    // ("binary search on V(v) with query eta(v)", Lemma 12): the boundary of V(p) is sorted
    // by angle around p, so the segment the ray leaves through is found by binary search.
    // The ray turns counterclockwise as theta grows, so a ray through a vertex of V(p) is
    // resolved to the segment counterclockwise after it. Returns -1 when the ray leaves P at p
    // at once (it points outside the interior angle at p).
    int edge_hit_after(int p, const Angle& th, Dir d) const {
        const auto W = world_axis(th.quadrant(), d);
        const FieldValue dx = value_at(W.first, th.t), dy = value_at(W.second, th.t);
        const auto& ch = V_[p].chain;
        const prs::Point& Z = P_.vertex(p);
        const FieldValue rx(Rational(ch[0].p.x - Z.x)), ry(Rational(ch[0].p.y - Z.y));
        // Half-turn of a direction measured counterclockwise from s_0: [0, pi) or [pi, 2 pi).
        auto half = [&](const FieldValue& x, const FieldValue& y) {
            const int c = sgn(rx * y - ry * x);
            return (c > 0 || (c == 0 && sgn(rx * x + ry * y) > 0)) ? 0 : 1;
        };
        const int hd = half(dx, dy);
        auto beyond = [&](size_t k) {  // s_k is strictly counterclockwise of the ray
            const FieldValue vx(Rational(ch[k].p.x - Z.x)), vy(Rational(ch[k].p.y - Z.y));
            const int hv = half(vx, vy);
            if (hv != hd) return hv > hd;
            return sgn(dx * vy - dy * vx) > 0;
        };
        size_t lo = 0, hi = ch.size();
        while (lo < hi) {
            const size_t mid = (lo + hi) / 2;
            if (beyond(mid)) hi = mid;
            else lo = mid + 1;
        }
        if (lo == 0 || lo == ch.size()) return -1;
        const int e = chain_edge(ch[lo - 1], ch[lo]);
        if (e < 0) throw std::logic_error("choi: ray from a vertex leaves through a window");
        return e;
    }
    // The polygon edge holding the boundary segment ab of a visibility polygon, or -1 (a window).
    int chain_edge(const prs::VisibilityPoint& a, const prs::VisibilityPoint& b) const {
        if (a.vertex >= 0 && (b.vertex == P_.next(a.vertex) || b.edge == a.vertex)) return a.vertex;
        if (a.edge >= 0 && (b.vertex == P_.next(a.edge) || b.edge == a.edge)) return a.edge;
        return -1;
    }
    // Ray shooting in P (Hershberger and Suri, as in Lemma 5).
    const prs::RayShooter& ray_shooter() const { return *rs_ptr_; }

    // The edge hit just behind vertex q by the ray from p through q (q a vertex of V(p)
    // where the boundary of V(p) leaves along a window), or -1.
    int edge_behind(int p, int q) const {
        const auto& ch = V_[p].chain;
        const prs::Point& Z = P_.vertex(p);
        for (size_t i = 0; i < ch.size(); ++i) {
            if (ch[i].vertex != q) continue;
            for (long j : {static_cast<long>(i) - 1, static_cast<long>(i) + 1}) {
                if (j < 0 || j >= static_cast<long>(ch.size())) continue;
                const auto& w = ch[static_cast<size_t>(j)];
                if (w.vertex >= 0 || w.edge < 0) continue;
                if (prs::orient(Z, P_.vertex(q), w.p) != 0) continue;
                const Rational along = (w.p.x - Z.x) * (P_.vertex(q).x - Z.x) + (w.p.y - Z.y) * (P_.vertex(q).y - Z.y);
                const Rational q2 = (P_.vertex(q).x - Z.x) * (P_.vertex(q).x - Z.x) +
                                    (P_.vertex(q).y - Z.y) * (P_.vertex(q).y - Z.y);
                if (along > q2) return w.edge;
            }
        }
        return -1;
    }
    long size() const {
        long s = 0;
        for (const auto& [k, v] : C_) s += static_cast<long>(v.size());
        for (const auto& row : L_)
            for (const auto& l : row) s += static_cast<long>(l[0].size() + l[1].size());
        for (int p = 0; p < n_; ++p) s += static_cast<long>(V_[p].chain.size());
        return s;
    }

   private:
    template <class E>
    static void sort_by_angle(std::vector<E>& v) {
        std::stable_sort(v.begin(), v.end(), [](const E& a, const E& b) { return a.th < b.th; });
    }

    void build_visibility() {
        V_.resize(n_);
        vis_.assign(n_, std::vector<char>(n_, 0));
        pieces_.assign(n_, std::vector<std::vector<std::pair<prs::Point, prs::Point>>>(n_));
        vis_edges_.assign(n_, {});
        left_.assign(n_, {});
        down_.assign(n_, {});
        parallel_for(static_cast<size_t>(n_), threads_, [&](size_t pi, int) {
            const int p = static_cast<int>(pi);
            V_[p] = prs::visibility_from_vertex(P_, p);
            const auto& ch = V_[p].chain;
            for (const auto& s : ch)
                if (s.vertex >= 0) vis_[p][s.vertex] = 1;
            // Pieces: the two edges at p, and consecutive chain points on a common edge.
            pieces_[p][p].push_back({P_.vertex(p), P_.vertex(P_.next(p))});
            pieces_[p][P_.prev(p)].push_back({P_.vertex(P_.prev(p)), P_.vertex(p)});
            auto edges_of = [&](const prs::VisibilityPoint& s) {
                if (s.vertex >= 0) return std::vector<int>{P_.prev(s.vertex), s.vertex};
                return std::vector<int>{s.edge};
            };
            for (size_t i = 0; i + 1 < ch.size(); ++i)
                for (int e : edges_of(ch[i]))
                    for (int f : edges_of(ch[i + 1]))
                        if (e == f) pieces_[p][e].push_back({ch[i].p, ch[i + 1].p});
            for (int e = 0; e < n_; ++e)
                if (!pieces_[p][e].empty()) vis_edges_[p].push_back(e);
            for (int v = 0; v < n_; ++v) {
                if (!vis_[p][v] || v == p) continue;
                left_[p].push_back({alignment_angle(P_.vertex(p), P_.vertex(v), Dir::MinusX), v});
                down_[p].push_back({alignment_angle(P_.vertex(p), P_.vertex(v), Dir::MinusY), v});
            }
            sort_by_angle(left_[p]);
            sort_by_angle(down_[p]);
        });
    }

    // a strictly upper-left of b at angle th.
    bool upper_left(int a, int b, const Angle& th) const {
        const LocalValue A = local_at(P_.vertex(a), th), B = local_at(P_.vertex(b), th);
        return sgn(A.x - B.x) < 0 && sgn(A.y - B.y) > 0;
    }

    // Fast O(1) exact test: returns false if the axis-aligned bounding box of edge e lies
    // strictly outside the closed disk D(AB) with diameter AB (so no right-angle corner on the
    // circle of diameter AB can lie on closed segment e in any orientation).
    bool edge_box_meets_disk(int e, const prs::Point& A, const prs::Point& B) const {
        const prs::Point& E1 = P_.vertex(e);
        const prs::Point& E2 = P_.vertex(P_.next(e));
        return box_meets_disk(E1.x < E2.x ? E1.x : E2.x, E1.x > E2.x ? E1.x : E2.x, E1.y < E2.y ? E1.y : E2.y,
                              E1.y > E2.y ? E1.y : E2.y, A, B);
    }
    // The same test for the box [x0, x1] x [y0, y1].
    static bool box_meets_disk(const Rational& x0, const Rational& x1, const Rational& y0, const Rational& y1,
                               const prs::Point& A, const prs::Point& B) {
        const Rational mx2 = A.x + B.x, my2 = A.y + B.y;
        const Rational ex0 = x0 * 2, ex1 = x1 * 2, ey0 = y0 * 2, ey1 = y1 * 2;
        const Rational dx = mx2 < ex0 ? (ex0 - mx2) : (mx2 > ex1 ? (mx2 - ex1) : Rational(0));
        const Rational dy = my2 < ey0 ? (ey0 - my2) : (my2 > ey1 ? (my2 - ey1) : Rational(0));
        const Rational abx = A.x - B.x, aby = A.y - B.y;
        return dx * dx + dy * dy <= abx * abx + aby * aby;
    }

    // Rotate vector (dx, dy) clockwise by q quarter turns (matches local_lin).
    static std::pair<Rational, Rational> rot_vec(const Rational& dx, const Rational& dy, int q) {
        switch (q & 3) {
            case 0: return {dx, dy};
            case 1: return {dy, -dx};
            case 2: return {-dx, -dy};
            default: return {-dy, dx};
        }
    }

    // Fast nonnegative roots for degree <= 2 polynomials (avoids FLINT / roots_memo_mutex when
    // Descartes' rule or discriminant proves zero nonnegative roots, or for rational roots).
    static std::vector<Angle> fast_quad_roots(const Poly& p0, int q) {
        const Poly p = trim(p0);
        std::vector<Angle> out;
        if (p.size() < 2) return out;
        if (p.size() == 2) {
            const Rational r = -p[0] / p[1];
            if (r >= 0) out.emplace_back(q, RealRoot(r));
            return out;
        }
        if (p.size() == 3) {
            Rational a = p[0], b = p[1], c = p[2];
            if (c < 0) {
                a = -a;
                b = -b;
                c = -c;
            }
            if (a > 0 && b >= 0) return out;
            const Rational disc = b * b - Rational(4) * a * c;
            if (disc < 0) return out;
            if (disc == 0) {
                const Rational r = -b / (Rational(2) * c);
                if (r >= 0) out.emplace_back(q, RealRoot(r));
                return out;
            }
        }
        return roots_in_quadrant(p, q);
    }

    void build_C() {
        // Per a, the lists C(a, b) in increasing b; inserted into C_ after all are built.
        std::vector<std::vector<std::pair<long, std::vector<CEntry>>>> rows(static_cast<size_t>(n_));
        parallel_for(static_cast<size_t>(n_), threads_, [&](size_t ai, int) {
            const int a = static_cast<int>(ai);
            for (int b = 0; b < n_; ++b) {
                if (a == b || !(P_.is_reflex(a) || P_.is_reflex(b))) continue;
                if (!vis_[a][b]) continue;  // a step joins mutually visible vertices
                rows[ai].emplace_back(static_cast<long>(a) * n_ + b, std::vector<CEntry>{});
                auto& list = rows[ai].back().second;
                const prs::Point& A = P_.vertex(a);
                const prs::Point& B = P_.vertex(b);
                for (int v = 0; v < n_; ++v) {
                    if (v == a || v == b || !vis_[a][v] || !vis_[b][v]) continue;
                    const prs::Point& W = P_.vertex(v);
                    if ((W.x - A.x) * (W.x - B.x) + (W.y - A.y) * (W.y - B.y) > 0) continue;  // outside D(ab)
                    const Angle th = alignment_angle(B, W, Dir::MinusX);
                    if (upper_left(a, b, th)) list.push_back({th, v, -1});
                }
                const Rational abx = A.x - B.x, aby = A.y - B.y;
                for (int e = 0; e < n_; ++e) {
                    if (pieces_[a][e].empty() || pieces_[b][e].empty()) continue;
                    if (!edge_box_meets_disk(e, A, B)) continue;
                    for (int q = 0; q < 4; ++q) {
                        // upper_left(a, b, th) needs (dx + dy*t < 0) and (dy - dx*t > 0) for some
                        // t >= 0, which is impossible whenever dx >= 0.
                        if (rot_vec(abx, aby, q).first >= 0) continue;
                        const LocalLin LA = local_lin(A, q), LB = local_lin(B, q);
                        const LocalLin E1 = local_lin(P_.vertex(e), q), E2 = local_lin(P_.vertex(P_.next(e)), q);
                        for (const Angle& th : fast_quad_roots(corner_on_line(frac(LA.X), frac(LB.Y), E1, E2), q)) {
                            if (!upper_left(a, b, th)) continue;
                            const LocalValue r{value_at(LA.X, th.t), value_at(LB.Y, th.t)};
                            if (!on_closed_segment(local_at(P_.vertex(e), th), local_at(P_.vertex(P_.next(e)), th), r))
                                continue;
                            if (!sees_point_on_edge(a, e, r, th) || !sees_point_on_edge(b, e, r, th)) continue;
                            list.push_back({th, -1, e});
                        }
                    }
                }
                sort_by_angle(list);
            }
        });
        for (auto& row : rows)
            for (auto& [key, list] : row) C_.emplace(key, std::move(list));
    }

    // L(p, e) only records orientations at which the corner c is the foot of a ray from p on
    // e: the list is read for the edge holding that foot (MaintainedStaircase), and its next
    // entry bounds the orientations over which the foot stays on e. The foot is the first point
    // the ray meets, so it is visible from p, and an entry whose c is not on a piece of e
    // visible from p can never be one. Only edges with a visible piece are scanned, against
    // the bounding box of their visible pieces, and each entry's c must lie on one.
    // t itself need not be visible from p: the ray down from the foot can pass a vertex that
    // p does not see.
    void build_L() {
        L_.assign(n_, {});
        std::vector<std::pair<int, int>> work;
        for (int p = 0; p < n_; ++p) {
            if (!P_.is_reflex(p)) continue;
            L_[p].assign(n_, {});
            for (int e : vis_edges_[p]) work.emplace_back(p, e);
        }
        parallel_for(work.size(), threads_, [&](size_t idx, int) {
            const auto [p, e] = work[idx];
            const prs::Point& Pp = P_.vertex(p);
            auto& lists = L_[p][e];
            const auto& pieces = pieces_[p][e];
            Rational bx0 = pieces[0].first.x, bx1 = bx0, by0 = pieces[0].first.y, by1 = by0;
            for (const auto& [s, f] : pieces)
                for (const prs::Point* x : {&s, &f}) {
                    if (x->x < bx0) bx0 = x->x;
                    if (x->x > bx1) bx1 = x->x;
                    if (x->y < by0) by0 = x->y;
                    if (x->y > by1) by1 = x->y;
                }
            for (int t = 0; t < n_; ++t) {
                if (t == p) continue;
                const prs::Point& Pt = P_.vertex(t);
                if (!box_meets_disk(bx0, bx1, by0, by1, Pp, Pt)) continue;
                const Rational tpx = Pt.x - Pp.x, tpy = Pt.y - Pp.y;
                for (int q = 0; q < 4; ++q) {
                    // t lower-left of p needs (dx + dy*t < 0) and (dy - dx*t < 0) for some
                    // t >= 0, which is impossible whenever dy >= 0.
                    if (rot_vec(tpx, tpy, q).second >= 0) continue;
                    const LocalLin LP = local_lin(Pp, q), LT = local_lin(Pt, q);
                    const LocalLin E1 = local_lin(P_.vertex(e), q), E2 = local_lin(P_.vertex(P_.next(e)), q);
                    for (bool left : {true, false}) {
                        const Poly poly = left ? corner_on_line(frac(LT.X), frac(LP.Y), E1, E2)
                                               : corner_on_line(frac(LP.X), frac(LT.Y), E1, E2);
                        for (const Angle& th : fast_quad_roots(poly, q)) {
                            const LocalValue Pv = local_at(Pp, th), Tv = local_at(Pt, th);
                            if (!(sgn(Tv.x - Pv.x) < 0 && sgn(Tv.y - Pv.y) < 0)) continue;  // t lower-left of p
                            const LocalValue c = left ? LocalValue{Tv.x, Pv.y} : LocalValue{Pv.x, Tv.y};
                            if (!on_closed_segment(local_at(P_.vertex(e), th),
                                                   local_at(P_.vertex(P_.next(e)), th), c))
                                continue;
                            if (!sees_point_on_edge(p, e, c, th)) continue;
                            lists[left ? 0 : 1].push_back({th, t, left});
                        }
                    }
                }
            }
            sort_by_angle(lists[0]);
            sort_by_angle(lists[1]);
        });
    }

    const prs::SimplePolygon& P_;
    int n_;
    int threads_ = 1;
    bool has_collinear_triple_ = false;
    std::unique_ptr<prs::RayShooter> rs_;
    const prs::RayShooter* rs_ptr_ = nullptr;
    std::vector<prs::VisibilityPolygon> V_;
    std::vector<std::vector<char>> vis_;
    std::vector<std::vector<std::vector<std::pair<prs::Point, prs::Point>>>> pieces_;
    std::vector<std::vector<int>> vis_edges_;
    std::vector<std::vector<DirEntry>> left_, down_;
    std::map<long, std::vector<CEntry>> C_;
    std::vector<std::vector<std::array<std::vector<LEntry>, 2>>> L_;
};

}  // namespace choi
