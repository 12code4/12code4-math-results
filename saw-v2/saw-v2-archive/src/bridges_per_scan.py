"""Scan of height functionals / sweep directions for bridges_per.c (float roots only; no rigour).

For each lattice and each height h = a x + b y (+ class offsets) of a candidate list:
  1. choose the sweep s among a few candidates by the largest span reachable within a state budget;
  2. grow W until the largest stage of the top strip exceeds the budget;
  3. two dual passes (float B, dB/dx) at Wmax and Newton roots of rho(sum_{W<=W'} A_W) = 1 for every W'.
Prints one line per (config, W'): states of the top strip and the float bound 1/x.

Usage: python bridges_per_scan.py BPER LATDIR NAME[,NAME..] [--budget 100000] [--sbudget 3000] [--tmax 600]
"""
import argparse
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from bridges_per_post import dual_root, parse  # noqa: E402

EST = {'honeycomb': 1.847759, '4-8-8': 1.80883, '4-6-12': 1.7871, '3-4-6-4': 2.564, 'kagome36': 2.560577,
       '3-3-3-3-6': 3.293, '3-3-3-4-4': 3.350, '3-3-4-3-4': 3.374, '3-12-12': 1.711041, 'square': 2.638159,
       'tri': 4.150797}
HEIGHTS = [(1, 0), (0, 1), (1, 1), (1, -1), (2, 1), (1, 2), (2, -1), (1, -2)]
SWEEPS = [(0, 1), (1, 0), (1, 1), (1, -1)]


GEONAME = {'honeycomb': '6.6.6', '3-12-12': '3.12.12', '4-8-8': '4.8.8', '4-6-12': '4.6.12', 'kagome36': '3.6.3.6',
           '3-4-6-4': '3.4.6.4', '3-3-3-4-4': '3.3.3.4.4', '3-3-4-3-4': '3.3.4.3.4', '3-3-3-3-6': '3.3.3.3.6'}


def geo_offsets(name, lat, a, b, K):
    """class offsets making h = K(a x + b y) + o_c the (rounded) linear functional of the TRUE positions:
    o_c = round(K (a, b) . (N f_c - X_c)), f_c = fractional coordinates of class c in archimedean_embed."""
    import archimedean_embed as ae
    with open(lat) as fh:
        N = int(fh.read().split()[0])
    A, V = ae.geom(GEONAME[name])
    F, X = ae.integer_embedding(A, V, N)
    return ','.join(str(int(round(K * (a * (N * f[0] - x[0]) + b * (N * f[1] - x[1]))))) for f, x in zip(F, X))


def run(args, timeout=None):
    r = subprocess.run(args, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError(r.stdout[-500:] + r.stderr[-500:])
    return r.stdout


def maxstage(bper, lat, h, s, off, W):
    out = run([bper, lat, str(h[0]), str(h[1]), str(s[0]), str(s[1])] + off + ['--wmin', str(W), '--struct', str(W)])
    m = 0
    for line in out.splitlines():
        if line.startswith('STRUCT'):
            m = max(m, int(line.split('maxstage=')[1].split()[0]))
    return m


def reach(bper, lat, h, s, off, budget, wcap=400):
    W, last, sizes = 0, 0, {}
    while W < wcap:
        W += 1
        m = maxstage(bper, lat, h, s, off, W)
        if m == 0:
            continue
        if m > budget:
            break
        sizes[W] = m
        last = W
    return last, sizes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('bper')
    ap.add_argument('latdir')
    ap.add_argument('names')
    ap.add_argument('--budget', type=int, default=100000)
    ap.add_argument('--sbudget', type=int, default=3000)
    ap.add_argument('--heights', default=None, help='a:b;a:b;... (default: built-in list)')
    ap.add_argument('--off', default=None, help='class offsets o0,o1,.. applied to every height')
    ap.add_argument('--geo', type=int, default=0, help='K > 0: heights K(ax+by) + geometric class offsets')
    a = ap.parse_args()
    heights = HEIGHTS if not a.heights else [tuple(int(z) for z in t.split(':')) for t in a.heights.split(';')]
    for name in a.names.split(','):
        lat = os.path.join(a.latdir, name + '.lat')
        for h in heights:
            off = ['--off', a.off] if a.off else []
            if a.geo:
                off = ['--off', geo_offsets(name, lat, h[0], h[1], a.geo)]
                h = (h[0] * a.geo, h[1] * a.geo)
            try:
                t0 = time.time()
                best = None
                for s in SWEEPS:
                    if h[0] * s[1] - h[1] * s[0] == 0:
                        continue
                    w, _ = reach(a.bper, lat, h, s, off, a.sbudget)
                    if best is None or w > best[0]:
                        best = (w, s)
                s = best[1]
                Wmax, sizes = reach(a.bper, lat, h, s, off, a.budget)
                x = 1 / (EST[name] * 0.999)
                dbf = os.path.join(HERE, f'_scan_{name}.txt')
                for it in range(2):
                    out = run([a.bper, lat, str(h[0]), str(h[1]), str(s[0]), str(s[1])] + off + ['--dual', str(Wmax), repr(x)])
                    with open(dbf, 'w') as fh:
                        fh.write(out)
                    rec = parse(dbf)
                    lam, d = dual_root(rec['db'], None, Wmax)
                    x = x - (lam - 1) / d
                rows = []
                for W in sorted(sizes):
                    lam, d = dual_root(rec['db'], None, W)
                    xr = x - (lam - 1) / d
                    rows.append((W, sizes[W], 1 / xr))
                os.remove(dbf)
                print(f'## {name} h=({h[0]},{h[1]}) off={off} s=({s[0]},{s[1]}) Wmax={Wmax} ({time.time() - t0:.0f}s)')
                for W, m, b in rows:
                    print(f'SCAN {name} h={h[0]},{h[1]} s={s[0]},{s[1]} W={W} maxstage={m} bound={b:.7f}')
            except Exception as e:  # keep scanning the other configurations
                print(f'## {name} h={h} ERROR {type(e).__name__}: {str(e)[-300:]}')
            sys.stdout.flush()


if __name__ == '__main__':
    main()
