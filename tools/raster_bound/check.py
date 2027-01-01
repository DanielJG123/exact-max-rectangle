"""Soundness check of cert.exe: with T = A*, the optimum itself must be kept.
For each polygon (the six tw186 cases, then random stars and staircases), solve it exactly with
choi_benchmark, run cert.exe with T = A*, and check:
  - the interval holding the optimum's orientation has UB >= A*;
  - every reflex vertex on the optimum's boundary is reached;
  - every edge touching the optimum is reached.
Usage: check.py <repo> <random count>."""
import math, os, random, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = sys.argv[1]
sys.path.insert(0, os.path.join(REPO, 'tools'))
import general_corpus as gc  # noqa: E402

BENCH = os.path.join(REPO, 'build', 'choi_benchmark.exe')
TOOL = os.path.join(HERE, 'cert.exe')
K, N = int(os.environ.get('K', 450)), int(os.environ.get('GRID', 400))
WORK = os.environ.get('WORK', os.path.join(HERE, 'work'))
os.makedirs(WORK, exist_ok=True)


def solve(name, ring):
    path = os.path.join(WORK, name + '.txt')
    with open(path, 'w', newline='\n') as f:
        f.write(f"POLYGON {name}\nRING " + ' '.join(f'{x!r} {y!r}' for x, y in ring) + '\n')
    out = subprocess.run([BENCH, path, '1', '1'], capture_output=True, text=True, check=True).stdout.splitlines()
    hdr = out[0].split(',')
    row = next(l.split(',') for l in out[1:] if ',largest,' in l)
    A = float(row[hdr.index('area')])
    i = hdr.index('x0')
    c = [float(v) for v in row[i:i + 8]]
    return A, [(c[0], c[1]), (c[2], c[3]), (c[4], c[5]), (c[6], c[7])]


def seg_dist(p, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    L = dx * dx + dy * dy
    t = 0 if L == 0 else max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L))
    return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)


def seg_seg(a, b, c, d):
    def cr(o, p, q): return (p[0] - o[0]) * (q[1] - o[1]) - (p[1] - o[1]) * (q[0] - o[0])
    if cr(a, b, c) * cr(a, b, d) < 0 and cr(c, d, a) * cr(c, d, b) < 0: return 0.0
    return min(seg_dist(a, c, d), seg_dist(b, c, d), seg_dist(c, a, b), seg_dist(d, a, b))


def check(name, ring, A, R):
    n = len(ring)
    inp = f"{n} " + ' '.join(f'{x!r} {y!r}' for x, y in ring) + f"\n{K} {N} {A!r}\n"
    out = subprocess.run([TOOL], input=inp, capture_output=True, text=True, check=True).stdout
    V, E, ub = {}, {}, []
    for line in out.splitlines():
        t = line.split()
        if t[0] == 'V': V[int(t[1])] = int(t[2])
        elif t[0] == 'E': E[int(t[1])] = int(t[2])
        elif t[0] == 'K': ub.append(float(t[2]))
    xs, ys = [p[0] for p in ring], [p[1] for p in ring]
    C = ((min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2)
    scale = max(math.hypot(x - C[0], y - C[1]) for x, y in ring)
    tol = 1e-7 * scale
    bad = []
    phi = math.atan2(R[1][1] - R[0][1], R[1][0] - R[0][0]) % (math.pi / 2)
    w = (math.pi / 2) / K
    ks = {int(phi / w) % K, int((phi - 1e-9) / w) % K, int((phi + 1e-9) / w) % K}
    if max(ub[k] for k in ks) < A * (1 - 1e-9): bad.append(f'UB {max(ub[k] for k in ks)} < A* {A} at phi={math.degrees(phi):.4f}')
    sides = [(R[i], R[(i + 1) % 4]) for i in range(4)]
    for v, c in V.items():
        if c == 0 and min(seg_dist(ring[v], a, b) for a, b in sides) <= tol: bad.append(f'reflex vertex {v} on the optimum, not reached')
    for e, c in E.items():
        if c == 0 and min(seg_seg(ring[e], ring[(e + 1) % n], a, b) for a, b in sides) <= tol: bad.append(f'edge {e} touches the optimum, not reached')
    touched_v = sum(1 for v in V if min(seg_dist(ring[v], a, b) for a, b in sides) <= tol)
    touched_e = sum(1 for e in E if min(seg_seg(ring[e], ring[(e + 1) % n], a, b) for a, b in sides) <= tol)
    never_v, never_e = sum(1 for c in V.values() if c == 0), sum(1 for c in E.values() if c == 0)
    print(f"{name}: n={n} touches {touched_v} reflex, {touched_e} edges | never reached {never_v}/{len(V)} reflex, "
          f"{never_e}/{n} edges | {'OK' if not bad else 'FAIL ' + '; '.join(bad)}", flush=True)
    return not bad


ok = True
for case in ['R11-office-long-facade36', 'R11-office-bays28-near', 'R11-traced-outline48', 'R11-traced-outline60',
             'g2-mild-n32-s0', 'g2-mild-n64-s0']:
    tw = os.path.join(HERE, 'data')
    v = list(map(float, open(os.path.join(tw, case + '.txt')).read().splitlines()[1].split()[1:]))
    ring = list(zip(v[0::2], v[1::2]))
    row = next(l.split(',') for l in open(os.path.join(tw, case + '.out')).read().splitlines() if ',largest,' in l)
    c = [float(x) for x in row[6:14]]
    ok &= check(case, ring, float(row[5]), [(c[0], c[1]), (c[2], c[3]), (c[4], c[5]), (c[6], c[7])])
rng = random.Random(186)
for i in range(int(sys.argv[2])):
    if i % 3 == 2:
        ring, name = gc.staircase_ring(rng.randint(3, 8), rng), f'stair{i}'
    else:
        ring, name = gc.star_ring(rng.randint(8, 24), rng.uniform(0.2, 0.7), rng), f'star{i}'
    ring = [(round(x, 9), round(y, 9)) for x, y in ring]
    A, R = solve(name, ring)
    ok &= check(name, ring, A, R)
print('ALL OK' if ok else 'FAILURES')
