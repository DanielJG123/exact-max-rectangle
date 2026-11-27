// Locally maximal rectangles of types C and D (Section 5) with u as the top side contact, read
// from the double staircase of u (spec/03 3.12).
//
// Type C: corner contacts at the top-right corner, on the edge e holding lambda-bar(u) (the
// foot of u's rightward ray), and at the bottom-left corner c, on S_theta(u):
// - C1: c at the midpoint of pq on an oblique segment of S_theta(u) (p, q: the line of the
//   oblique edge e' with the top line and with the right side; as for B3, the paper's
//   "midpoint of p = l cap eta(lambda-bar(u)) and q = l cap delta(lambda-bar(u))"), or on an
//   extremal vertex of S_theta(u) (the closest point of the segment when the midpoint is off
//   it, at a vertex);
// - C2: another side contact p on the left: c = delta-bar(p), the upper end of the oblique
//   segment of the type (B) step (p, b');
// - C3: another side contact on the bottom: q left of u, the lower end of a type (B) step with
//   oblique edge e', c = eta-bar(q); or v right of u, the lower end of the last step
//   (v, lambda-bar(u)) of S_{theta+pi/2}(u), c on the oblique segment of S_theta(u) at v's
//   height (as B2's g(q) case).
// The right half is feasible when S_{theta+pi/2}(u) at c's height is in its last step and
// (lambda-bar_x, c_y) is not cut by that step's oblique edge. The mirror placement (corner
// contacts at the top-left and bottom-right) is found on the mirror image of P.
//
// Type D: corner contacts at both top corners, on the edges e' and e holding eta-bar(u) and
// lambda-bar(u); the rectangle spans [eta-bar_x, lambda-bar_x] below u. Only the first step of
// S_theta(u) and the last of S_{theta+pi/2}(u) matter:
// - D1: a bottom corner on the oblique edge of one of them (bottom-left on the first step's,
//   bottom-right on the last step's);
// - D2: a side contact on the bottom: the first tip of S_theta(u), or the lower end of the last
//   step of S_{theta+pi/2}(u).
// D is its own mirror image.
//
// This version recomputes the candidates between every two consecutive events.
#pragma once

#include "choi/families.hpp"

namespace choi {

namespace cd_detail {
enum Id { C1 = 31, C2 = 32, C3 = 33, D1 = 41, D2 = 42 };
}

class TypeC {
   public:
    TypeC(const EventMap& M, int u)
        : P_(M.polygon()), u_(u), E_(M, u, [this](const DoubleStaircase& ds, const Angle& s, std::vector<Family>& out) {
              generate(ds, s, out);
          }) {}
    const std::vector<LocalMaxF>& maxima() const { return E_.maxima(); }

   private:
    void generate(const DoubleStaircase& ds, const Angle& s, std::vector<Family>& out) const {
        const Charts H{P_};
        const int u = u_;
        const int e = ds.right().down_edge();          // holds lambda-bar(u)
        const int le = ds.low().left_edge(), de = ds.low().down_edge(), rle = ds.right().left_edge();
        const auto rights = ds.right().steps();
        const Step rl = rights.back();                  // (a', lambda-bar(u))
        const int ra = rl.a, ro = rl.oblique;
        // (lambda-bar_x, y) in S_{theta+pi/2}(u)'s region: the last step holds y, not cut.
        auto right_ok = [H, u, e, ra, ro, rle](int c, const Frac& y) {
            const Frac T = H.Y(u, c), R = H.x_on(e, c, T);
            std::vector<Poly> g{Charts::ge(y, ra >= 0 ? H.Y(ra, c) : H.y_on(rle, c, H.X(u, c)))};
            if (ro >= 0) g.push_back(H.side(ro, c, R, y));
            return g;
        };
        auto rect_with_corner = [H, u, e](std::function<std::pair<Frac, Frac>(int)> corner) {
            return [H, u, e, corner](int c) {
                const Frac T = H.Y(u, c), R = H.x_on(e, c, T);
                const auto [cx, cy] = corner(c);
                return std::array<Frac, 4>{cx, cy, R, T};
            };
        };
        auto reflex = [&](int w) { return w >= 0 && P_.is_reflex(w); };
        std::vector<int> vertices;
        for (const Step& ls : ds.low().steps()) {
            for (int w : {ls.a, ls.b})
                if (w >= 0 && std::find(vertices.begin(), vertices.end(), w) == vertices.end()) vertices.push_back(w);
            if (ls.oblique < 0) continue;
            const int ep = ls.oblique, up = ls.a, lo = ls.b;
            auto up_x = [H, u, up, le](int c) { return up >= 0 ? H.X(up, c) : H.x_on(le, c, H.Y(u, c)); };
            auto low_y = [H, u, lo, de](int c) { return lo >= 0 ? H.Y(lo, c) : H.y_on(de, c, H.X(u, c)); };
            {  // C1: the midpoint.
                auto corner = [H, u, e, ep](int c) {
                    const Frac T = H.Y(u, c), R = H.x_on(e, c, T);
                    return std::make_pair(Charts::mid(H.x_on(ep, c, T), R), Charts::mid(T, H.y_on(ep, c, R)));
                };
                Family f;
                f.id = {cd_detail::C1, -1, ep, e};
                f.rect = rect_with_corner(corner);
                f.conditions = [corner, up_x, low_y, right_ok](int c) {
                    const auto [cx, cy] = corner(c);
                    auto g = right_ok(c, cy);
                    g.push_back(Charts::ge(cx, up_x(c)));
                    g.push_back(Charts::ge(cy, low_y(c)));
                    return g;
                };
                out.push_back(f);
            }
            if (reflex(up) && ep != up) {  // C2: the left contact p = up, corner delta-bar(p)
                auto corner = [H, up, ep](int c) { return std::make_pair(H.X(up, c), H.y_on(ep, c, H.X(up, c))); };
                Family f;
                f.id = {cd_detail::C2, up, ep, e};
                f.rect = rect_with_corner(corner);
                f.conditions = [corner, right_ok](int c) { return right_ok(c, corner(c).second); };
                out.push_back(f);
            }
            if (reflex(lo) && ep != P_.prev(lo)) {  // C3: the bottom contact q = lo, corner eta-bar(q)
                auto corner = [H, lo, ep](int c) { return std::make_pair(H.x_on(ep, c, H.Y(lo, c)), H.Y(lo, c)); };
                Family f;
                f.id = {cd_detail::C3, lo, ep, e};
                f.rect = rect_with_corner(corner);
                f.conditions = [corner, right_ok](int c) { return right_ok(c, corner(c).second); };
                out.push_back(f);
            }
        }
        for (int w : vertices) {  // C1 with the corner on an extremal vertex
            auto corner = [H, w](int c) { return std::make_pair(H.X(w, c), H.Y(w, c)); };
            Family f;
            f.id = {cd_detail::C1, w, -1, e};
            f.rect = rect_with_corner(corner);
            f.conditions = [corner, right_ok](int c) { return right_ok(c, corner(c).second); };
            out.push_back(f);
        }
        // C3 with the bottom contact v right of u: the last step (v, lambda-bar(u)) of type (A),
        // and S_theta(u) on an oblique segment at v's height.
        if (reflex(ra) && ro < 0) {
            const int v = ra;
            const auto ls = ds.low().step_at_height(local_at(P_.vertex(v), s).y, &s);
            if (ls && ls->oblique >= 0) {
                const int ep = ls->oblique, up = ls->a;
                auto corner = [H, v, ep](int c) { return std::make_pair(H.x_on(ep, c, H.Y(v, c)), H.Y(v, c)); };
                auto up_x = [H, u, up, le](int c) { return up >= 0 ? H.X(up, c) : H.x_on(le, c, H.Y(u, c)); };
                Family f;
                f.id = {cd_detail::C3, v, ep, e};
                f.rect = rect_with_corner(corner);
                f.conditions = [corner, up_x](int c) { return std::vector<Poly>{Charts::ge(corner(c).first, up_x(c))}; };
                out.push_back(f);
            }
        }
    }

    const prs::SimplePolygon& P_;
    int u_;
    FamilyEngine E_;
};

class TypeD {
   public:
    TypeD(const EventMap& M, int u)
        : P_(M.polygon()), u_(u), E_(M, u, [this](const DoubleStaircase& ds, const Angle&, std::vector<Family>& out) {
              generate(ds, out);
          }) {}
    const std::vector<LocalMaxF>& maxima() const { return E_.maxima(); }

   private:
    void generate(const DoubleStaircase& ds, std::vector<Family>& out) const {
        const Charts H{P_};
        const int u = u_;
        const int le = ds.low().left_edge(), re = ds.right().down_edge(), de = ds.low().down_edge(), rle = ds.right().left_edge();
        const Step fl = ds.low().steps().front(), rl = ds.right().steps().back();
        const int fb = fl.b, fo = fl.oblique, ra = rl.a, ro = rl.oblique;
        auto L = [H, u, le](int c) { return H.x_on(le, c, H.Y(u, c)); };
        auto R = [H, u, re](int c) { return H.x_on(re, c, H.Y(u, c)); };
        // (eta-bar_x, y) in S_theta(u)'s region: the first step holds y, not cut.
        auto left_ok = [H, u, fb, fo, de, L](int c, const Frac& y) {
            std::vector<Poly> g{Charts::ge(y, fb >= 0 ? H.Y(fb, c) : H.y_on(de, c, H.X(u, c)))};
            if (fo >= 0) g.push_back(H.side(fo, c, L(c), y));
            return g;
        };
        auto right_ok = [H, u, ra, ro, rle, R](int c, const Frac& y) {
            std::vector<Poly> g{Charts::ge(y, ra >= 0 ? H.Y(ra, c) : H.y_on(rle, c, H.X(u, c)))};
            if (ro >= 0) g.push_back(H.side(ro, c, R(c), y));
            return g;
        };
        auto family = [&](std::vector<int> id, std::function<Frac(int)> bottom, std::function<std::vector<Poly>(int)> cond) {
            Family f;
            f.id = std::move(id);
            f.rect = [H, u, L, R, bottom](int c) { return std::array<Frac, 4>{L(c), bottom(c), R(c), H.Y(u, c)}; };
            f.conditions = std::move(cond);
            out.push_back(f);
        };
        auto reflex = [&](int w) { return w >= 0 && P_.is_reflex(w); };
        // (An oblique edge holding the foot itself would put the corner at u's height.)
        if (fo >= 0 && fo != le) {  // D1, bottom-left corner on the first step's oblique edge
            auto y = [H, fo, L](int c) { return H.y_on(fo, c, L(c)); };
            family({cd_detail::D1, 0, le, re, fo}, y, [y, right_ok](int c) { return right_ok(c, y(c)); });
        }
        if (ro >= 0 && ro != re) {  // D1, bottom-right corner on the last step's oblique edge
            auto y = [H, ro, R](int c) { return H.y_on(ro, c, R(c)); };
            family({cd_detail::D1, 1, le, re, ro}, y, [y, left_ok](int c) { return left_ok(c, y(c)); });
        }
        if (reflex(fb) && fo < 0) {  // D2, the first tip on the bottom
            auto y = [H, fb](int c) { return H.Y(fb, c); };
            family({cd_detail::D2, fb, le, re}, y, [y, right_ok](int c) { return right_ok(c, y(c)); });
        }
        if (reflex(ra) && ro < 0) {  // D2, the lower end of the last step of S_{theta+pi/2}(u)
            auto y = [H, ra](int c) { return H.Y(ra, c); };
            family({cd_detail::D2, ra, le, re}, y, [y, left_ok](int c) { return left_ok(c, y(c)); });
        }
    }

    const prs::SimplePolygon& P_;
    int u_;
    FamilyEngine E_;
};

}  // namespace choi
