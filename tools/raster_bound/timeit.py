import os, subprocess, sys, time
for kn in [(90, 100), (180, 200), (450, 400), (900, 800)]:
    for c in sys.argv[1:]:
        v = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', f'{c}.txt')).read().splitlines()[1].split()[1:]
        inp = f"{len(v) // 2} {' '.join(v)}\n{kn[0]} {kn[1]} 0\n"
        t = time.perf_counter(); subprocess.run([os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cert.exe')], input=inp, capture_output=True, text=True, check=True)
        print(f"K={kn[0]} N={kn[1]} {c}: {time.perf_counter() - t:.2f}s", flush=True)
