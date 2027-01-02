#pragma once
// A certified raster bound for the outer search (issue #186; prototype in tools/raster_bound).
// Orientations [0, 90 deg) in K intervals; for each, P is rotated to the interval's middle angle
// m about its bounding-box centre C, and every test is grown by eps = Rmax * (half-width), the
// farthest a point of P moves within the interval, plus eta = 1e-9 * Rmax for rounding.
//   Upper raster: cells whose grown box meets P, so every rectangle in P at an angle of the
//   interval lies in a rectangle of marked cells.
//   Lower raster: cells inside P: a real rectangle in P, so LB is at most the optimum.
// A vertex or edge is reached if, grown by eps + eta, it meets a maximal marked rectangle with
// area >= LB in some interval. One never reached touches no rectangle in P with area >= LB.
// Rounding. The caller centres P exactly before rounding to doubles, so every input is within
// u * Rmax of its exact value (u = 2^-53) and every coordinate below is O(Rmax). Each computed
// quantity is a rotation (cos m, sin m), a subtraction, an edge crossing
// a.x + (y - a.y) (b.x - a.x) / (b.y - a.y) (a ratio in [0, 1] times |b.x - a.x|, each factor a
// single rounding: relative error, not amplified on flat edges), a grid line y0 + r c, or a cell
// index floor((x - x0) / c). Each is within a few u of its exact value on magnitudes of at most
// a few Rmax, and the computed rotation is a rotation by m + O(u) scaled by 1 + O(u), which moves
// points by O(u Rmax). So every position is within about 100 u Rmax (2e-14 Rmax) of its exact
// value, and eta = 1e-9 Rmax pads every test in the conservative direction by far more: cells
// that should be marked are, and the inner rectangle is inside P. Areas: the threshold is
// LB (1 - 1e-6), far below LB's rounding. Assumes cos and sin within 1e-12 of exact, and Rmax in
// [1e-100, 1e100] (checked: otherwise everything is reported reached).
#include <algorithm>
#include <cmath>
#include <vector>

namespace choi {
namespace raster_bound_detail {

struct RPt { double x, y; };
using RPoly = std::vector<RPt>;
using Iv = std::vector<std::pair<double, double>>;

// Spans of the polygon's cross-section at y (crossings paired).
inline void scan(const RPoly& p, double y, Iv& out) {
    std::vector<double> xs;
    const size_t n = p.size();
    for (size_t i = 0; i < n; ++i) {
        const RPt a = p[i], b = p[(i + 1) % n];
        if ((a.y <= y && y < b.y) || (b.y <= y && y < a.y)) xs.push_back(a.x + (y - a.y) * (b.x - a.x) / (b.y - a.y));
    }
    std::sort(xs.begin(), xs.end());
    out.clear();
    for (size_t i = 0; i + 1 < xs.size(); i += 2) out.emplace_back(xs[i], xs[i + 1]);
}
// x-extents of the edges clipped to the band [yl, yh].
inline void edges_in_band(const RPoly& p, double yl, double yh, Iv& out) {
    out.clear();
    const size_t n = p.size();
    for (size_t i = 0; i < n; ++i) {
        const RPt a = p[i], b = p[(i + 1) % n];
        if (std::max(a.y, b.y) < yl || std::min(a.y, b.y) > yh) continue;
        if (a.y == b.y) {
            out.emplace_back(std::min(a.x, b.x), std::max(a.x, b.x));
            continue;
        }
        const double t0 = std::clamp((yl - a.y) / (b.y - a.y), 0.0, 1.0), t1 = std::clamp((yh - a.y) / (b.y - a.y), 0.0, 1.0);
        const double u = a.x + t0 * (b.x - a.x), v = a.x + t1 * (b.x - a.x);
        out.emplace_back(std::min(u, v), std::max(u, v));
    }
}

// Upper raster: cell (i, r) marked if [x0 + i c - g, x0 + (i+1) c + g] x [same in y] meets P.
// The x-projection of P within a band is inside the spans at the band's bottom plus the
// clipped edges: from any point of P in the band, straight down to the bottom either crosses
// an edge (at the same x) or stays in P.
inline void upper(const RPoly& p, double x0, double y0, double c, int nx, int ny, double g, std::vector<char>& out) {
    out.assign(static_cast<size_t>(nx) * ny, 0);
    Iv sp, ed;
    for (int r = 0; r < ny; ++r) {
        const double yl = y0 + r * c - g, yh = y0 + (r + 1) * c + g;
        scan(p, yl, sp);
        edges_in_band(p, yl, yh, ed);
        sp.insert(sp.end(), ed.begin(), ed.end());
        char* row = &out[static_cast<size_t>(r) * nx];
        for (auto [a, b] : sp) {
            const int i0 = std::max(0, static_cast<int>(std::floor((a - g - x0) / c))),
                      i1 = std::min(nx - 1, static_cast<int>(std::floor((b + g - x0) / c)));
            for (int i = i0; i <= i1; ++i) row[i] = 1;
        }
    }
}
// Lower raster: cells inside P with margin h (in the spans at both band edges, no edge in the
// band grown by h).
inline void lower(const RPoly& p, double x0, double y0, double c, int nx, int ny, double h, std::vector<char>& out) {
    out.assign(static_cast<size_t>(nx) * ny, 0);
    Iv lo, hi, ed;
    std::vector<char> a_in(nx), b_in(nx);
    auto fill = [&](const Iv& v, std::vector<char>& f) {
        std::fill(f.begin(), f.end(), 0);
        for (auto [a, b] : v) {
            const int i0 = std::max(0, static_cast<int>(std::ceil((a + h - x0) / c))),
                      i1 = std::min(nx - 1, static_cast<int>(std::floor((b - h - x0) / c)) - 1);
            for (int i = i0; i <= i1; ++i) f[i] = 1;
        }
    };
    for (int r = 0; r < ny; ++r) {
        const double ylo = y0 + r * c, yhi = ylo + c;
        scan(p, ylo + h, lo);
        scan(p, yhi - h, hi);
        fill(lo, a_in);
        fill(hi, b_in);
        char* row = &out[static_cast<size_t>(r) * nx];
        for (int i = 0; i < nx; ++i) row[i] = a_in[i] && b_in[i];
        edges_in_band(p, ylo - h, yhi + h, ed);
        for (auto [a, b] : ed) {
            const int i0 = std::max(0, static_cast<int>(std::floor((a - h - x0) / c))),
                      i1 = std::min(nx - 1, static_cast<int>(std::floor((b + h - x0) / c)));
            for (int i = i0; i <= i1; ++i) row[i] = 0;
        }
    }
}

// Largest all-ones rectangle (cells). With cov: the union of the maximal ones-rectangles with at
// least T cells (every ones-rectangle lies in a maximal one).
inline long long largest(const std::vector<char>& g, int nx, int ny, double T, std::vector<char>* cov) {
    std::vector<int> h(nx + 1, 0), st, diff;
    if (cov) diff.assign(static_cast<size_t>(nx + 1) * (ny + 1), 0);
    long long best = 0;
    for (int r = 0; r < ny; ++r) {
        for (int i = 0; i < nx; ++i) h[i] = g[static_cast<size_t>(r) * nx + i] ? h[i] + 1 : 0;
        h[nx] = 0;
        st.clear();
        for (int i = 0; i <= nx; ++i) {
            while (!st.empty() && h[st.back()] >= h[i]) {
                const int H = h[st.back()];
                st.pop_back();
                const int L = st.empty() ? 0 : st.back() + 1;
                const long long a = static_cast<long long>(H) * (i - L);
                best = std::max(best, a);
                if (cov && H > 0 && a >= T) {
                    const int r0 = r - H + 1, r1 = r + 1;
                    diff[static_cast<size_t>(r0) * (nx + 1) + L] += 1;
                    diff[static_cast<size_t>(r0) * (nx + 1) + i] -= 1;
                    diff[static_cast<size_t>(r1) * (nx + 1) + L] -= 1;
                    diff[static_cast<size_t>(r1) * (nx + 1) + i] += 1;
                }
            }
            st.push_back(i);
        }
    }
    if (cov) {
        cov->assign(static_cast<size_t>(nx) * ny, 0);
        std::vector<int> acc(static_cast<size_t>(nx + 1) * (ny + 1), 0);
        for (int r = 0; r <= ny; ++r)
            for (int i = 0; i <= nx; ++i) {
                int v = diff[static_cast<size_t>(r) * (nx + 1) + i];
                if (r > 0) v += acc[static_cast<size_t>(r - 1) * (nx + 1) + i];
                if (i > 0) v += acc[static_cast<size_t>(r) * (nx + 1) + i - 1];
                if (r > 0 && i > 0) v -= acc[static_cast<size_t>(r - 1) * (nx + 1) + i - 1];
                acc[static_cast<size_t>(r) * (nx + 1) + i] = v;
                if (r < ny && i < nx) (*cov)[static_cast<size_t>(r) * nx + i] = v > 0;
            }
    }
    return best;
}

}  // namespace raster_bound_detail

struct RasterReach {
    double lb = 0;                          // area of a rectangle in P (doubles)
    std::vector<char> vertex, edge;         // reached (1) or not (0); vertex: reflex only, others 1
};

inline RasterReach raster_reach(const std::vector<std::pair<double, double>>& pts, int K = 450, int N = 400) {
    using namespace raster_bound_detail;
    const int n = static_cast<int>(pts.size());
    RPoly P(n);
    for (int i = 0; i < n; ++i) P[i] = {pts[i].first, pts[i].second};
    double sa = 0, xmn = 1e300, xmx = -1e300, ymn = 1e300, ymx = -1e300;
    for (int i = 0; i < n; ++i) {
        const RPt a = P[i], b = P[(i + 1) % n];
        sa += a.x * b.y - a.y * b.x;
        xmn = std::min(xmn, a.x), xmx = std::max(xmx, a.x), ymn = std::min(ymn, a.y), ymx = std::max(ymx, a.y);
    }
    const RPt C{(xmn + xmx) / 2, (ymn + ymx) / 2};
    double Rmax = 0;
    for (auto q : P) Rmax = std::max(Rmax, std::hypot(q.x - C.x, q.y - C.y));
    const double eta = 1e-9 * Rmax;
    if (!(Rmax >= 1e-100 && Rmax <= 1e100)) {  // out of the range the rounding argument covers
        RasterReach all;
        all.vertex.assign(static_cast<size_t>(n), 1);
        all.edge.assign(static_cast<size_t>(n), 1);
        return all;
    }
    std::vector<int> reflex;
    for (int i = 0; i < n; ++i) {
        const RPt a = P[(i + n - 1) % n], b = P[i], c = P[(i + 1) % n];
        if (((b.x - a.x) * (c.y - b.y) - (b.y - a.y) * (c.x - b.x)) * sa < 0) reflex.push_back(i);
    }
    // Coarse to fine: Kc intervals on a grid of N / 2 first; then each coarse interval that can
    // still hold area >= the coarse LB is split into K / Kc fine ones on the full grid. A coarse
    // interval with UB below the threshold holds no such rectangle, so it adds nothing below.
    struct Frame { RPoly Pr; double x0, y0, c, eps; int nx, ny; std::vector<char> up; };
    const double PI = std::acos(-1.0);
    // A frame of the interval [m - D, m + D], with its inner raster (lb given: raises *lb) or its
    // upper raster (lb null). Each pass finds its lower bound first, then builds, covers and drops
    // one upper raster at a time, so only one grid is held (PR #199 review: 58 MiB otherwise).
    auto build = [&](double m, double D, int grid, double* lb) {
        Frame f;
        f.eps = Rmax * D;  // arc bound: |p(theta) - p(m)| <= |p - C| |theta - m|
        const double co = std::cos(m), si = std::sin(m);
        f.Pr.resize(n);
        double a0 = 1e300, a1 = -1e300, b0 = 1e300, b1 = -1e300;
        for (int i = 0; i < n; ++i) {
            const double x = P[i].x - C.x, y = P[i].y - C.y;
            f.Pr[i] = {co * x + si * y, -si * x + co * y};
            a0 = std::min(a0, f.Pr[i].x), a1 = std::max(a1, f.Pr[i].x), b0 = std::min(b0, f.Pr[i].y), b1 = std::max(b1, f.Pr[i].y);
        }
        f.c = std::max(a1 - a0, b1 - b0) / grid;
        const double pad = f.eps + 2 * f.c;
        f.x0 = a0 - pad, f.y0 = b0 - pad;
        f.nx = static_cast<int>(std::ceil((a1 - a0 + 2 * pad) / f.c)) + 1;
        f.ny = static_cast<int>(std::ceil((b1 - b0 + 2 * pad) / f.c)) + 1;
        if (lb) {
            std::vector<char> g;
            lower(f.Pr, f.x0, f.y0, f.c, f.nx, f.ny, eta, g);
            *lb = std::max(*lb, largest(g, f.nx, f.ny, 0, nullptr) * f.c * f.c);
        } else {
            upper(f.Pr, f.x0, f.y0, f.c, f.nx, f.ny, f.eps + eta, f.up);
        }
        return f;
    };
    std::vector<char> cov;
    // Counts the reflex vertices and edges reached in one frame at threshold T; false if the frame
    // holds no rectangle with area >= T (the interval is not live).
    auto cover = [&](const Frame& f, double T, std::vector<int>& vcount, std::vector<int>& ecount) {
        {
            const double Tc = T * (1 - 1e-9) / (f.c * f.c);
            if (largest(f.up, f.nx, f.ny, Tc, &cov) < Tc) return false;
            const double g = f.eps + eta;
            auto hits = [&](double x, double y, double rad) {  // a cov cell meets the square (x, y) +- rad
                const int i0 = std::max(0, static_cast<int>(std::floor((x - rad - f.x0) / f.c))),
                          i1 = std::min(f.nx - 1, static_cast<int>(std::floor((x + rad - f.x0) / f.c)));
                const int j0 = std::max(0, static_cast<int>(std::floor((y - rad - f.y0) / f.c))),
                          j1 = std::min(f.ny - 1, static_cast<int>(std::floor((y + rad - f.y0) / f.c)));
                for (int j = j0; j <= j1; ++j)
                    for (int i = i0; i <= i1; ++i)
                        if (cov[static_cast<size_t>(j) * f.nx + i]) return true;
                return false;
            };
            for (size_t q = 0; q < reflex.size(); ++q)
                if (hits(f.Pr[reflex[q]].x, f.Pr[reflex[q]].y, g)) ++vcount[q];
            for (int e = 0; e < n; ++e) {
                const RPt a = f.Pr[e], b = f.Pr[(e + 1) % n];
                const int s = 1 + static_cast<int>(std::hypot(b.x - a.x, b.y - a.y) / (0.5 * f.c));  // sample spacing <= c/2
                const double rad = g + 0.25 * f.c + eta;
                for (int q = 0; q <= s; ++q)
                    if (hits(a.x + (b.x - a.x) * q / s, a.y + (b.y - a.y) * q / s, rad)) {
                        ++ecount[static_cast<size_t>(e)];
                        break;
                    }
            }
        }
        return true;
    };
    const int split = 5, Kc = std::max(1, K / split);
    const double Dc = 0.25 * PI / Kc, Df = Dc / split;
    const int gc = std::max(1, N / 2);
    double LB = 0;
    for (int k = 0; k < Kc; ++k) build((2 * k + 1) * Dc, Dc, gc, &LB);
    const double Tcoarse = LB * (1 - 1e-6);
    std::vector<int> vcount(reflex.size(), 0), ecount(static_cast<size_t>(n), 0), live;
    for (int k = 0; k < Kc; ++k)
        if (cover(build((2 * k + 1) * Dc, Dc, gc, nullptr), Tcoarse, vcount, ecount)) live.push_back(k);
    // The coarse pass is looser than the fine one, so if it rules out nothing the fine pass rarely
    // pays for itself (G2-radial8, S11-spiky12 on issue #186): report everything reached.
    if (std::all_of(vcount.begin(), vcount.end(), [](int c) { return c > 0; }) &&
        std::all_of(ecount.begin(), ecount.end(), [](int c) { return c > 0; })) {
        RasterReach all;
        all.lb = LB;
        all.vertex.assign(static_cast<size_t>(n), 1);
        all.edge.assign(static_cast<size_t>(n), 1);
        return all;
    }
    // Only the live coarse intervals are refined: the others hold no rectangle with area >= Tcoarse,
    // and the fine threshold is at least Tcoarse.
    for (int k : live)
        for (int j = 0; j < split; ++j) build(2 * k * Dc + (2 * j + 1) * Df, Df, N, &LB);
    const double T = LB * (1 - 1e-6);  // below the inner rectangle's area, with room for rounding
    vcount.assign(reflex.size(), 0);
    ecount.assign(static_cast<size_t>(n), 0);
    for (int k : live)
        for (int j = 0; j < split; ++j) cover(build(2 * k * Dc + (2 * j + 1) * Df, Df, N, nullptr), T, vcount, ecount);
    RasterReach out;
    out.lb = LB;
    out.vertex.assign(static_cast<size_t>(n), 1);
    for (size_t q = 0; q < reflex.size(); ++q) out.vertex[static_cast<size_t>(reflex[q])] = vcount[q] > 0;
    out.edge.resize(static_cast<size_t>(n));
    for (int e = 0; e < n; ++e) out.edge[static_cast<size_t>(e)] = ecount[e] > 0;
    return out;
}

}  // namespace choi
