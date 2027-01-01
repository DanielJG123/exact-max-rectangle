// #186 dry run: a certified raster bound, and which reflex vertices and edges of P it can rule out.
// Orientations [0, 90 deg) are split into K intervals. For interval k with middle angle m and
// half-width D, P is rotated by -m about its bounding-box centre C. At any angle in the interval,
// every point of P is within eps = Rmax * D of where it is at m (Rmax = max |p - C|).
//   Upper raster: cells whose box grown by eps (+ eta) meets P at m. Every rectangle in P at any
//   angle of the interval lies in a rectangle of marked cells (same grid, in the rotating frame).
//   Lower raster: cells inside P at m (shrunk by eta): a real rectangle in P, so a lower bound LB.
// Threshold T: LB (largest inner-raster rectangle over all intervals) unless given.
// A vertex or edge of P is "reached" in interval k if, grown by eps + eta, it meets the union of
// the maximal marked rectangles with area >= T. Not reached in any interval: no rectangle in P
// with area >= T touches it, at any orientation.
// eta = 1e-9 * Rmax covers the double rounding (about 1e-15 * Rmax).
//
// Input (stdin): n x y ... ; K N T (T <= 0: use LB).
// Output: "LB value", "K k UB" per interval, "V idx count" per reflex vertex, "E idx count" per edge.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <vector>

struct Pt { double x, y; };
using Poly = std::vector<Pt>;
using Iv = std::vector<std::pair<double, double>>;

// Spans of the polygon's cross-section at y (crossings paired).
static void scan(const Poly& p, double y, Iv& out) {
    std::vector<double> xs;
    const size_t n = p.size();
    for (size_t i = 0; i < n; ++i) {
        const Pt a = p[i], b = p[(i + 1) % n];
        if ((a.y <= y && y < b.y) || (b.y <= y && y < a.y)) xs.push_back(a.x + (y - a.y) * (b.x - a.x) / (b.y - a.y));
    }
    std::sort(xs.begin(), xs.end());
    out.clear();
    for (size_t i = 0; i + 1 < xs.size(); i += 2) out.emplace_back(xs[i], xs[i + 1]);
}
// x-extents of the edges clipped to the band [yl, yh].
static void edges_in_band(const Poly& p, double yl, double yh, Iv& out) {
    out.clear();
    const size_t n = p.size();
    for (size_t i = 0; i < n; ++i) {
        const Pt a = p[i], b = p[(i + 1) % n];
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
static void upper(const Poly& p, double x0, double y0, double c, int nx, int ny, double g, std::vector<char>& out) {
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
static void lower(const Poly& p, double x0, double y0, double c, int nx, int ny, double h, std::vector<char>& out) {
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
static long long largest(const std::vector<char>& g, int nx, int ny, double T, std::vector<char>* cov) {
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

int main() {
    int n;
    std::cin >> n;
    Poly P(n);
    for (auto& q : P) std::cin >> q.x >> q.y;
    int K, N;
    double Tgiven;
    std::cin >> K >> N >> Tgiven;
    double sa = 0, xmn = 1e300, xmx = -1e300, ymn = 1e300, ymx = -1e300;
    for (int i = 0; i < n; ++i) {
        const Pt a = P[i], b = P[(i + 1) % n];
        sa += a.x * b.y - a.y * b.x;
        xmn = std::min(xmn, a.x), xmx = std::max(xmx, a.x), ymn = std::min(ymn, a.y), ymx = std::max(ymx, a.y);
    }
    const Pt C{(xmn + xmx) / 2, (ymn + ymx) / 2};
    double Rmax = 0;
    for (auto q : P) Rmax = std::max(Rmax, std::hypot(q.x - C.x, q.y - C.y));
    const double eta = 1e-9 * Rmax;
    std::vector<int> reflex;
    for (int i = 0; i < n; ++i) {
        const Pt a = P[(i + n - 1) % n], b = P[i], c = P[(i + 1) % n];
        if (((b.x - a.x) * (c.y - b.y) - (b.y - a.y) * (c.x - b.x)) * sa < 0) reflex.push_back(i);
    }
    const double PI = std::acos(-1.0), D = 0.25 * PI / K;  // half-width of each interval
    const double eps = Rmax * D;                             // arc bound: |p(theta) - p(m)| <= |p - C| |theta - m|
    struct Frame { Poly Pr; double x0, y0, c; int nx, ny; };
    std::vector<Frame> fr(K);
    std::vector<long long> ub(K);
    std::vector<std::vector<char>> up(K);
    double LB = 0;
    for (int k = 0; k < K; ++k) {
        const double m = (2 * k + 1) * D, co = std::cos(m), si = std::sin(m);
        Frame& f = fr[k];
        f.Pr.resize(n);
        double a0 = 1e300, a1 = -1e300, b0 = 1e300, b1 = -1e300;
        for (int i = 0; i < n; ++i) {
            const double x = P[i].x - C.x, y = P[i].y - C.y;
            f.Pr[i] = {co * x + si * y, -si * x + co * y};
            a0 = std::min(a0, f.Pr[i].x), a1 = std::max(a1, f.Pr[i].x), b0 = std::min(b0, f.Pr[i].y), b1 = std::max(b1, f.Pr[i].y);
        }
        f.c = std::max(a1 - a0, b1 - b0) / N;
        const double pad = eps + 2 * f.c;
        f.x0 = a0 - pad, f.y0 = b0 - pad;
        f.nx = static_cast<int>(std::ceil((a1 - a0 + 2 * pad) / f.c)) + 1;
        f.ny = static_cast<int>(std::ceil((b1 - b0 + 2 * pad) / f.c)) + 1;
        std::vector<char> g;
        lower(f.Pr, f.x0, f.y0, f.c, f.nx, f.ny, eta, g);
        LB = std::max(LB, largest(g, f.nx, f.ny, 0, nullptr) * f.c * f.c);
        upper(f.Pr, f.x0, f.y0, f.c, f.nx, f.ny, eps + eta, up[k]);
    }
    const double T = Tgiven > 0 ? Tgiven : LB;
    std::printf("LB %.17g\nT %.17g\nEPS %.6g CELL %.6g\n", LB, T, eps, fr[0].c);
    std::vector<int> vcount(reflex.size(), 0), ecount(n, 0);
    std::vector<char> cov;
    for (int k = 0; k < K; ++k) {
        const Frame& f = fr[k];
        const double Tc = T * (1 - 1e-9) / (f.c * f.c);
        ub[k] = largest(up[k], f.nx, f.ny, Tc, &cov);
        std::printf("K %d %.6g\n", k, ub[k] * f.c * f.c);
        if (ub[k] < Tc) continue;  // no rectangle with area >= T at any angle of this interval
        const double g = eps + eta;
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
            const Pt a = f.Pr[e], b = f.Pr[(e + 1) % n];
            const int s = 1 + static_cast<int>(std::hypot(b.x - a.x, b.y - a.y) / (0.5 * f.c));  // sample spacing <= c/2
            const double rad = g + 0.25 * f.c + eta;
            for (int q = 0; q <= s; ++q)
                if (hits(a.x + (b.x - a.x) * q / s, a.y + (b.y - a.y) * q / s, rad)) {
                    ++ecount[e];
                    break;
                }
        }
    }
    for (int e = 0; e < n; ++e) std::printf("E %d %d\n", e, ecount[e]);
    for (size_t q = 0; q < reflex.size(); ++q) std::printf("V %d %d\n", reflex[q], vcount[q]);
}
