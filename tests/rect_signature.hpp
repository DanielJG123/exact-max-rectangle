// Exact contact signatures of rectangles, shared by the reference comparisons (issue #44).
#pragma once

#include "choi/rotation.hpp"
#include "pattern_reference.hpp"
#include "prs/polygon.hpp"

#include <algorithm>
#include <array>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace choi_test {

using choi::FieldValue;
using choi::RealRoot;

using Sig = std::vector<int>;
inline std::string show_sig(const Sig& s) {
    std::string out;
    for (int x : s) {
        if (!out.empty()) out += " ";
        out += x >= 2000 ? "e" + std::to_string(x - 2000) : x >= 1000 ? "c" + std::to_string(x - 1000) : "v" + std::to_string(x);
    }
    return out;
}

// box: left, bottom, right, top at chart q, t.
inline Sig signature(const prs::SimplePolygon& P, int q, const RealRoot& t, const std::array<FieldValue, 4>& box) {
    const FieldValue &L = box[0], &B = box[1], &R = box[2], &T = box[3];
    const int n = P.size();
    std::vector<std::pair<FieldValue, FieldValue>> V;
    for (int w = 0; w < n; ++w) {
        const auto l = choi::local_lin(P.vertex(w), q);
        V.emplace_back(choi::value_at(l.X, t), choi::value_at(l.Y, t));
    }
    Sig s;
    for (int w = 0; w < n; ++w) {
        const auto& [X, Y] = V[static_cast<size_t>(w)];
        const bool onL = sgn(X - L) == 0, onR = sgn(X - R) == 0, onB = sgn(Y - B) == 0, onT = sgn(Y - T) == 0;
        const bool inx = sgn(X - L) > 0 && sgn(X - R) < 0, iny = sgn(Y - B) > 0 && sgn(Y - T) < 0;
        if (((onT || onB) && inx) || ((onL || onR) && iny)) s.push_back(w);
        if ((onL || onR) && (onT || onB)) s.push_back(1000 + w);
    }
    const std::pair<const FieldValue*, const FieldValue*> corners[4] = {{&L, &T}, {&R, &T}, {&R, &B}, {&L, &B}};
    for (int e = 0; e < n; ++e) {
        const auto& a = V[static_cast<size_t>(e)];
        const auto& b = V[static_cast<size_t>(P.next(e))];
        for (const auto& [cx, cy] : corners) {
            const FieldValue dx = b.first - a.first, dy = b.second - a.second;
            if (sgn(dx * (*cy - a.second) - dy * (*cx - a.first)) != 0) continue;
            if (sgn((*cx - a.first) * dx + (*cy - a.second) * dy) > 0 && sgn((*cx - b.first) * dx + (*cy - b.second) * dy) < 0)
                s.push_back(2000 + e);
        }
    }
    std::sort(s.begin(), s.end());
    s.erase(std::unique(s.begin(), s.end()), s.end());
    return s;
}

// The contacts of a determining set, in the signature's numbering.
inline Sig own_of(const prs::SimplePolygon& P, const pref::DS& Z) {
    Sig own;
    for (int w : Z.sc)
        if (w >= 0) own.push_back(w);
    for (int c = 0; c < 4; ++c) {
        if (Z.cc[c] < 0) continue;
        if (Z.shape >= 0 && Z.shape / 2 == c)
            own.push_back(1000 + (Z.shape % 2 == 0 ? Z.cc[c] : P.next(Z.cc[c])));
        else
            own.push_back(2000 + Z.cc[c]);
    }
    std::sort(own.begin(), own.end());
    return own;
}

using Reported = std::set<std::pair<Sig, RealRoot>>;  // (signature, t) of production maxima

// Why a reference interval end that the type under test does not report may be left out
// (issue #44): another production type reports the same rectangle (`production`), or a
// determining set of any reference subtype holding it shows that it is not a local maximum
// over P's rectangles (feasible next to it with the area growing away, or a pinned corner
// sliding to a larger rectangle). The result is empty if nothing explains it, and contains
// "NOT" if it is a local maximum of a subtype outside `compared` that production does not
// report. `compared`: subtypes whose maxima the calling test already compares itself.
// For a rectangle with two opposite corners at vertices (corner contacts 1000 + w): whether
// turning it about the fixed diagonal, to the rational orientations t0 +- 2^-k (k = 16, 24,
// 32, 40, all four on one side), gives a larger rectangle in P. Evidence, not a proof, that it
// is not a local maximum (issue #44).
inline bool diagonal_grows(const prs::SimplePolygon& P, const pref::Reference& ref, const Sig& sig, int q, const RealRoot& t0,
                           const std::array<FieldValue, 4>& box) {
    using choi::Rational;
    std::vector<int> cv;
    for (int x : sig)
        if (x >= 1000 && x < 2000) cv.push_back(x - 1000);
    const FieldValue tf = t0.is_rational() ? FieldValue(t0.rational_value()) : FieldValue::generator(t0);
    const FieldValue a0 = (box[2] - box[0]) * (box[3] - box[1]) / (FieldValue(1) + tf * tf);
    for (size_t i = 0; i < cv.size(); ++i)
        for (size_t j = i + 1; j < cv.size(); ++j) {
            const auto A = choi::local_coordinates(P.vertex(cv[i]), q, tf), B = choi::local_coordinates(P.vertex(cv[j]), q, tf);
            if (sgn(A.x - B.x) == 0 || sgn(A.y - B.y) == 0) continue;  // adjacent corners, not a diagonal
            for (int side : {-1, 1}) {
                bool all = true;
                for (int k : {16, 24, 32, 40}) {
                    const Rational d = Rational(1) / Rational(mpz_class(1) << k);
                    // A rational orientation within about d of t0 on this side.
                    const Rational tk = side > 0 ? choi::rational_between(t0, RealRoot(Rational(t0.approx() + d.get_d())))
                                                 : choi::rational_between(RealRoot(Rational(t0.approx() - d.get_d())), t0);
                    const auto a = choi::local_coordinates(P.vertex(cv[i]), q, tk), b = choi::local_coordinates(P.vertex(cv[j]), q, tk);
                    const Rational L = std::min(a.x, b.x), R = std::max(a.x, b.x), Bm = std::min(a.y, b.y), T = std::max(a.y, b.y);
                    const Rational area = (R - L) * (T - Bm) / (1 + tk * tk);
                    if (!(FieldValue(area) > a0) || !ref.box_in_polygon(L, Bm, R, T, q, tk)) {
                        all = false;
                        break;
                    }
                }
                if (all) return true;
            }
        }
    return false;
}

// Whether one side of the rectangle (box in chart q at t0) can move outwards, at the same
// orientation, with the rectangle staying in P: tested exactly in Q(t0) at the moves 2^-16,
// 2^-24, 2^-32 and 2^-40 (all four for one side). The area grows, so the rectangle is not a
// local maximum. Evidence, not a proof (issue #44).
inline bool side_pushes(const pref::Reference& ref, int q, const RealRoot& t0, const std::array<FieldValue, 4>& box) {
    using choi::Rational;
    const FieldValue tf = t0.is_rational() ? FieldValue(t0.rational_value()) : FieldValue::generator(t0);
    for (int side = 0; side < 4; ++side) {  // left, bottom, right, top
        bool all = true;
        for (int k : {16, 24, 32, 40}) {
            const FieldValue d(Rational(1) / Rational(mpz_class(1) << k));
            std::array<FieldValue, 4> b = box;
            b[static_cast<size_t>(side)] = side < 2 ? b[static_cast<size_t>(side)] - d : b[static_cast<size_t>(side)] + d;
            if (!ref.box_in_polygon(b[0], b[1], b[2], b[3], q, tf)) {
                all = false;
                break;
            }
        }
        if (all) return true;
    }
    return false;
}

inline std::string explain_end(const prs::SimplePolygon& P, const pref::Reference& ref, const Reported& production,
                               const Sig& sig, int q, const RealRoot& t, const std::array<FieldValue, 4>& box,
                               const std::set<std::string>& compared) {
    if (production.count({sig, t})) return "reported by production";
    if (side_pushes(ref, q, t, box)) return "not a local maximum: a side moves outwards inside P";
    if (diagonal_grows(P, ref, sig, q, t, box)) return "not a local maximum: turning about its diagonal of corner vertices gives larger ones";
    std::string bad;
    for (int u = 0; u < P.size(); ++u) {
        if (!P.is_reflex(u)) continue;
        for (const pref::Pattern& base : pref::canonical_subtypes())
            for (const pref::Pattern& pl : pref::placements(base))
                for (const pref::DS& Z : ref.determining_sets(u, pl)) {
                    // Z's contacts hold for the rectangle: a corner on edge e also holds when the
                    // corner is at an end of e, and a side contact w when w is at a corner.
                    bool holds = true;
                    for (int x : own_of(P, Z)) {
                        const bool in = std::binary_search(sig.begin(), sig.end(), x) ||
                                        (x < 1000 && std::binary_search(sig.begin(), sig.end(), 1000 + x));
                        const bool at_end = x >= 2000 && (std::binary_search(sig.begin(), sig.end(), 1000 + (x - 2000)) ||
                                                          std::binary_search(sig.begin(), sig.end(), 1000 + P.next(x - 2000)));
                        holds = holds && (in || at_end);
                    }
                    if (!holds) continue;
                    const auto st = ref.classify_at(Z, q, t, box);
                    if (st == pref::Reference::Standing::NotLMR)
                        return "not a local maximum: " + pl.str() + " top " + std::to_string(u) + " grows away";
                    if (st == pref::Reference::Standing::LocalMax) {
                        // A pinned corner that slides to a larger rectangle (spec/03 3.19).
                        if (ref.slides_to_larger(Z, q, t))
                            return "not a local maximum: the pinned corner of " + pl.str() + " top " + std::to_string(u) +
                                   " slides to a larger rectangle";
                        if (!compared.count(base.subtype))
                            bad = "a local maximum of " + pl.str() + " top " + std::to_string(u) + ", NOT reported by production";
                    }
                }
    }
    return bad;
}

}  // namespace choi_test
