"""Scan -> choose height -> certified production, for one lattice, within a time budget (Actions).

1. Float scan over the height list (bridges_per_scan.py logic) with state budget SBUD; for each config the
   best float bound among spans whose top-strip largest stage has <= SEL states.
2. Pick the config with the largest such bound.
3. Certified runs at increasing spans (skipping spans without top vertices) until the time budget.

Usage: python3 bridges_per_pipeline.py BPER LATDIR NAME BUDGET_SECONDS OUTPREFIX [--sbud 20000] [--sel 20000]
        [--heights "a:b;..."] [--geo K] [--force "a b s1 s2|off"]
"""
import argparse
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bridges_per_scan as sc  # noqa: E402
from bridges_per_post import dual_root, parse  # noqa: E402


def has_top(lat, h, off, W):
    """True if some start class has a vertex at height h0 + W (cheap; mirrors has_top() in bridges_per.c)."""
    import math
    with open(lat) as fh:
        t = fh.read().split()
    N, C = int(t[0]), int(t[1])
    pos, k = [], 2
    for _ in range(C):
        px, py, d = int(t[k]), int(t[k + 1]), int(t[k + 2]); k += 3 + 2 * d
        pos.append((px, py))
    o = [int(z) for z in off[1].split(',')] if off and off[0] == '--off' else [0] * C
    base = [h[0] * p[0] + h[1] * p[1] + o[c] for c, p in enumerate(pos)]
    g = N * math.gcd(h[0], h[1])
    return any((base[i] + W - base[c]) % g == 0 for i in range(C) for c in range(C))


def scan_config(bper, lat, name, h, off, sbud):
    best = None
    for s in sc.SWEEPS:
        if h[0] * s[1] - h[1] * s[0] == 0:
            continue
        w, _ = sc.reach(bper, lat, h, s, off, max(300, sbud // 30))
        if best is None or w > best[0]:
            best = (w, s)
    s = best[1]
    Wmax, sizes = sc.reach(bper, lat, h, s, off, sbud)
    x = 1 / (sc.EST[name] * 0.999)
    dbf = f'_pipe_{name}.txt'
    for _ in range(2):
        out = sc.run([bper, lat, str(h[0]), str(h[1]), str(s[0]), str(s[1])] + off + ['--dual', str(Wmax), repr(x)])
        with open(dbf, 'w') as fh:
            fh.write(out)
        rec = parse(dbf)
        lam, d = dual_root(rec['db'], None, Wmax)
        x = x - (lam - 1) / d
    rows = []
    for W in sorted(sizes):
        lam, d = dual_root(rec['db'], None, W)
        rows.append((W, sizes[W], 1 / (x - (lam - 1) / d)))
    os.remove(dbf)
    return s, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('bper'); ap.add_argument('latdir'); ap.add_argument('name')
    ap.add_argument('budget', type=float); ap.add_argument('prefix')
    ap.add_argument('--sbud', type=int, default=20000)
    ap.add_argument('--sel', type=int, default=20000)
    ap.add_argument('--heights', default=None)
    ap.add_argument('--geo', type=int, default=0)
    ap.add_argument('--force', default=None, help='"a b s1 s2|off" skips the scan')
    ap.add_argument('--wcap', type=int, default=400)
    ap.add_argument('--wstart', type=int, default=None)
    ap.add_argument('--wstep', type=int, default=1)
    ap.add_argument('--scalar-check', action='store_true')
    ap.add_argument('--extra', default='', help='extra bper arguments, e.g. "--sym 0 1 1 0"')
    a = ap.parse_args()
    T0 = time.time()
    name, lat = a.name, os.path.join(a.latdir, a.name + '.lat')
    if a.force:
        hs, offs = a.force.split('|')
        v = [int(z) for z in hs.split()]
        h, s, off = (v[0], v[1]), (v[2], v[3]), ([] if offs in ('', '-') else ['--off', offs])
        W0 = None
        off = off + a.extra.split()
    else:
        heights = sc.HEIGHTS if not a.heights else [tuple(int(z) for z in t.split(':')) for t in a.heights.split(';')]
        cands = []
        for h0 in heights:
            h, off = h0, []
            if a.geo:
                off = ['--off', sc.geo_offsets(name, lat, h0[0], h0[1], a.geo)]
                h = (h0[0] * a.geo, h0[1] * a.geo)
            try:
                s, rows = scan_config(a.bper, lat, name, h, off, a.sbud)
            except Exception as e:
                print(f'PIPE {name} h={h} ERROR {type(e).__name__}: {str(e)[-300:]}'); continue
            ok = [r for r in rows if r[1] <= a.sel]
            if not ok:
                continue
            bw = max(ok, key=lambda r: r[2])
            print(f'PIPE {name} h={h} off={off} s={s} best W={bw[0]} maxstage={bw[1]} float bound={bw[2]:.7f}  (rows: ' +
                  ', '.join(f'{r[0]}:{r[1]}:{r[2]:.5f}' for r in rows) + ')')
            sys.stdout.flush()
            cands.append((round(bw[2], 7), -bw[1], h, s, off, bw[0]))
        cands.sort(reverse=True)
        _, _, h, s, off, W0 = cands[0]
        print(f'PIPE {name} CHOSEN h={h} s={s} off={off} (scan {time.time() - T0:.0f}s)')
    sys.stdout.flush()
    # certified production
    pred = sc.EST[name] * 0.99
    if W0 is None:
        W0 = 1
    W = a.wstart if a.wstart else max(1, W0 - 2)
    times, bounds = [], []
    while W <= a.wcap:
        if not has_top(lat, h, off, W):
            W += a.wstep
            continue
        t = time.time()
        out = f'{a.prefix}_W{W}.txt'
        cmd = [a.bper, lat, str(h[0]), str(h[1]), str(s[0]), str(s[1])] + off + ['--run', str(W), repr(pred), '--newton', '8', '--eps', '1e-9']
        with open(out, 'w') as fh:
            fh.write('# command: ' + ' '.join(cmd) + '\n'); fh.flush()
            r = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT)
        dt = time.time() - t
        if r.returncode != 0:
            print(f'CERTRUN {name} W={W} FAILED rc={r.returncode} ({dt:.0f}s)'); break
        p = subprocess.run([sys.executable, os.path.join(HERE, 'bridges_per_post.py'), 'post', out, '--cert-out', f'{a.prefix}_W{W}_cert.txt'],
                           capture_output=True, text=True)
        line = [z for z in p.stdout.splitlines() if z.startswith(('CERTIFIED', 'NOT'))]
        print(f'CERTRUN {name} W={W} time={dt:.1f}s :: {line[0] if line else p.stdout[-300:]}'); sys.stdout.flush()
        if line and line[0].startswith('CERTIFIED'):
            bounds.append(float(line[0].split(' = ')[-1].split(' >=')[0]))
        times.append(dt)
        pred = bounds[-1] + 0.8 * (bounds[-1] - bounds[-2]) if len(bounds) >= 2 else (bounds[-1] * 1.0005 if bounds else pred)
        ratio = times[-1] / times[-2] if len(times) >= 2 and times[-2] > 2 else 2.0
        nxt = times[-1] * max(ratio, 1.2)
        if time.time() - T0 + nxt > a.budget:
            print(f'CERTRUN {name} stop: next predicted {nxt:.0f}s, elapsed {time.time() - T0:.0f}s, budget {a.budget:.0f}s')
            break
        W += a.wstep
    sys.stdout.flush()
    # matrix vs scalar (one-class renewal) float roots at the last certified span: measures the matrix gain
    if bounds and a.scalar_check:
        Wl = W if W <= a.wcap else W - a.wstep
        while Wl > 0 and not os.path.exists(f'{a.prefix}_W{Wl}_cert.txt'):
            Wl -= a.wstep
        out = sc.run([a.bper, lat, str(h[0]), str(h[1]), str(s[0]), str(s[1])] + off + ['--dual', str(Wl), repr(1 / bounds[-1])])
        dbf = f'{a.prefix}_dual.txt'
        with open(dbf, 'w') as fh:
            fh.write(out)
        rec = parse(dbf)
        x0 = 1 / bounds[-1]
        lam, d = dual_root(rec['db'], None, Wl)
        print(f'MATRIX {name} W={Wl} float root 1/x = {1 / (x0 - (lam - 1) / d):.9f}')
        for i in sorted({k[0] for k in rec['db']}):
            try:
                lam, d = dual_root(rec['db'], i, Wl)
                print(f'SCALAR {name} W={Wl} class {i}: float root 1/x = {1 / (x0 - (lam - 1) / d):.9f}')
            except Exception as e:
                print(f'SCALAR {name} class {i}: {type(e).__name__}')
        sys.stdout.flush()


if __name__ == '__main__':
    main()
