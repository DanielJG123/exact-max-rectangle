"""Search for interior maxima of the B3 midpoint rectangle's area over orientation (spec/03 3.19).

Floating point, no polygon: u = (0, 1), a random right contact v and a random line l. At
each of 4000 orientations the rectangle has top through u, right side through v and its
bottom-left corner at the midpoint of pq (p, q: l with the top line and the right side).
Prints the interior local maximum with the widest valid run around it, or None.

    python tools/b3_midpoint_search.py            # with the side-contact conditions
    python tools/b3_midpoint_search.py --no-sides # without u, v strictly inside their sides
"""
import sys

import math
import random

SIDES = "--no-sides" not in sys.argv
def rect(u, v, a, d, th):
    # local frame rotated by th: X = x cos + y sin, Y = -x sin + y cos
    c, s = math.cos(th), math.sin(th)
    L = lambda p: (p[0]*c + p[1]*s, -p[0]*s + p[1]*c)
    U, V, A, D = L(u), L(v), L(a), L(d)  # line through A with direction D (local)
    D = (d[0]*c + d[1]*s, -d[0]*s + d[1]*c)
    if not (U[0] < V[0] and U[1] > V[1]): return None
    T, R = U[1], V[0]
    if abs(D[1]) < 1e-12 or abs(D[0]) < 1e-12: return None
    px = A[0] + (T - A[1]) * D[0] / D[1]
    qy = A[1] + (R - A[0]) * D[1] / D[0]
    if not (px < R and qy < T): return None
    cx, cy = (px + R) / 2, (T + qy) / 2
    if SIDES and not (cx < U[0] and cy < V[1]):  # u, v strictly inside the top and right sides
        return None
    return (R - cx) * (T - cy), (cx, cy), U, V
random.seed(1)
best = None
for trial in range(20000):
    u = (0.0, 1.0); v = (random.uniform(0.2, 2), random.uniform(-1, 0.8))
    a = (random.uniform(-3, 0), random.uniform(-3, 0)); ang = random.uniform(0, math.pi); d = (math.cos(ang), math.sin(ang))
    ths = [i * 2 * math.pi / 4000 for i in range(4000)]
    vals = [rect(u, v, a, d, t) for t in ths]
    for i in range(1, 3999):
        if vals[i-1] and vals[i] and vals[i+1]:
            if vals[i][0] > vals[i-1][0] and vals[i][0] > vals[i+1][0]:
                # interior maximum; record the run width around it
                j = i
                while j > 0 and vals[j-1]: j -= 1
                k = i
                while k < 3999 and vals[k+1]: k += 1
                margin = min(i - j, k - i)
                if best is None or margin > best[0]:
                    best = (margin, u, v, a, d, ths[i], vals[i][0])
print(best)
