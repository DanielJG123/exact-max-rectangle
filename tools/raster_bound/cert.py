"""#186 dry run: solver time a certified raster bound would let us skip (no solver change)."""
import os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
TW = os.path.join(HERE, 'data')
TOOL = os.path.join(HERE, 'cert.exe')
K, N = int(os.environ.get('K', 450)), int(os.environ.get('GRID', 400))


def coverage(ring, T):
    inp = f"{len(ring)} " + ' '.join(f'{x!r} {y!r}' for x, y in ring) + f"\n{K} {N} {T!r}\n"
    out = subprocess.run([TOOL], input=inp, capture_output=True, text=True, check=True).stdout
    V, E, ub, info = {}, {}, [], {}
    for line in out.splitlines():
        t = line.split()
        if t[0] == 'V': V[int(t[1])] = int(t[2])
        elif t[0] == 'E': E[int(t[1])] = int(t[2])
        elif t[0] == 'K': ub.append(float(t[2]))
        elif t[0] in ('LB', 'T'): info[t[0]] = float(t[1])
        elif t[0] == 'EPS': info['eps'], info['cell'] = float(t[1]), float(t[3])
    return V, E, ub, info


for case in sys.argv[1:]:
    ring_line = open(os.path.join(TW, case + '.txt')).read().splitlines()[1].split()[1:]
    v = list(map(float, ring_line))
    ring = list(zip(v[0::2], v[1::2]))
    out_lines = open(os.path.join(TW, case + '.out')).read().splitlines()
    hdr = out_lines[0].split(',')
    row = next(l.split(',') for l in out_lines[1:] if l.startswith(case + ','))
    total, A = float(row[hdr.index('seconds')]), float(row[hdr.index('area')])
    vtx, tasks, fts = {}, [], []
    for line in open(os.path.join(TW, case + '.err')):
        t = line.split()
        if not t: continue
        if t[0] == 'VTX': vtx[int(t[1])] = (float(t[2]), float(t[3]))
        elif t[0] == 'TASKT': tasks.append((int(t[1]), int(t[2]), int(t[3]), float(t[4])))
        elif t[0] == 'FT': fts.append((tuple(int(x) for x in t[1:5]), float(t[5])))
    # Solver vertex index -> ring index, by coordinates.
    to_ring = {}
    for k, (x, y) in vtx.items():
        j = min(range(len(ring)), key=lambda j: (ring[j][0] - x) ** 2 + (ring[j][1] - y) ** 2)
        to_ring[k] = j
    # Solver edge k runs from vertex k to vertex k+1; in ring numbering, the edge between
    # to_ring[k] and to_ring[k+1] (either direction if the solver reversed the ring).
    n = len(ring)
    def ring_edge(k):
        a, b = to_ring[k], to_ring[(k + 1) % n]
        if (a + 1) % n == b: return a
        assert (b + 1) % n == a, 'edge mapping'
        return b
    ae = sum(t[3] for t in tasks)
    shared = sum(t[3] for t in tasks if t[2] == 0)
    fe = sum(s for _, s in fts)
    for label, T in (('own LB', 0.0), ('T = A*', A)):
        V, E, ub, info = coverage(ring, T)
        assert info['LB'] <= A * (1 + 1e-12), 'lower bound above the optimum'
        assert max(ub) >= A * (1 - 1e-12), 'upper bound below the optimum'
        Tu = info['T']
        skip_ae = sum(t[3] for t in tasks if V.get(to_ring[t[1]], 1) == 0)
        skip_f = sum(s for Z, s in fts if any(e >= 0 and E[ring_edge(e)] == 0 for e in Z))
        never_v = sum(1 for c in V.values() if c == 0)
        never_e = sum(1 for c in E.values() if c == 0)
        live = sum(1 for u in ub if u >= Tu * (1 - 1e-9)) / len(ub)
        print(f"{case} [{label}] LB/A*={info['LB'] / A:.4f} eps/cell={info['eps'] / info['cell']:.2f} "
              f"intervals live {live:.1%} | reflex never reached {never_v}/{len(V)}, edges {never_e}/{n} | "
              f"skippable A-E {skip_ae:.2f}s, F_eval {skip_f:.2f}s = {100 * (skip_ae + skip_f) / total:.1f}% of {total:.1f}s",
              flush=True)
