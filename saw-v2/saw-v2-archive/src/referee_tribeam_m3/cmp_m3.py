"""Referee comparisons for the triangular beam port (machine 3, 2026-11-26).  Exact rationals throughout;
shares no code with bridges_tri_post.py / bridges_post.py / tri_beam_check.py.

  python cmp_m3.py beamoff ORIG.txt NEW.txt          # identical output lines (timings stripped)
  python cmp_m3.py bcert FILE...                       # BEAMLOW <= CERT upper end of span L (Lemma 4 tail)
  python cmp_m3.py series SERIES.txt DFS...            # bridges_tri.c --series vs tri_dfs.c counts
  python cmp_m3.py sandwich DFS_DIR FILE...            # fixed R rows: poly_{e<=R-1}(x) <= beam(K=0), beam(K) <= poly_{e<=R}(x)
Exit status 0 iff every check holds (an injected control must therefore exit 1).
"""
import glob
import os
import re
import sys
from fractions import Fraction

TIMING = re.compile(r'(rss=|build=|mem=|^\d+(\.\d+)?s$|^\(?\d+\.\ds|^total$)')


def hx(s):
    return Fraction(float.fromhex(s))


def norm(path):
    out = []
    with open(path, encoding='utf-8', errors='replace') as fh:
        for line in fh:
            if line.startswith('#') or line.startswith('FATAL'):
                continue
            w = [t for t in line.split('#')[0].split() if not TIMING.search(t)]
            if w:
                out.append(' '.join(w))
    return out


def cmd_beamoff(a, b):
    la, lb = norm(a), norm(b)
    same = la == lb
    print(f"beamoff {os.path.basename(a)} vs {os.path.basename(b)}: {len(la)} / {len(lb)} lines, identical: {same}")
    if not same:
        for i, (x, y) in enumerate(zip(la, lb)):
            if x != y:
                print(f"  first difference at line {i}:\n    {x}\n    {y}")
                break
    return same


def parse_cert(path):
    """XC blocks: x, CERT lines (L, l) -> (lo, hi), BEAMLOW lines (L, K, P, rows)."""
    xc, cert, beam = None, {}, []
    with open(path, encoding='utf-8', errors='replace') as fh:
        for line in fh:
            w = line.split('#')[0].split()
            if not w:
                continue
            if w[0] == 'XC':
                xc = float.fromhex(w[2])
            elif w[0] == 'CERT':
                L, l = int(w[1]), int(w[2])
                plo, phi, chi, th = (hx(t) for t in w[3:7])
                assert 0 <= th < 1
                cert[(L, l)] = (plo, phi + chi * th / (1 - th))
            elif w[0] == 'BEAMLOW':
                beam.append((int(w[1]), int(w[2]), hx(w[3]), int(w[4])))
    return xc, cert, beam


def cmd_bcert(files):
    ok, n, worst = True, 0, None
    for f in files:
        xc, cert, beam = parse_cert(f)
        if not beam:
            print(f"{os.path.basename(f)}: no BEAMLOW lines")
            ok = False
            continue
        for (L, K, P, rows) in beam:
            lo, hi = cert[(L, L)]
            good = P <= hi
            n += 1
            ok &= good
            rel = (P - lo) / lo
            worst = rel if worst is None else max(worst, rel)
            if K == 0:          # no pruning: must reproduce the exact lower pass up to the truncated tail
                k0 = abs(rel) < Fraction(1, 10 ** 9)
                ok &= k0
            if not good or K == 0:
                print(f"{os.path.basename(f)}: L={L} K={K} rows={rows} (P-lo)/lo={float(rel):+.3e} "
                      f"P<=hi: {good}{'' if K else '  K=0 within 1e-9 of lo: ' + str(k0)}")
    print(f"bcert: {n} beam values, all <= exact hi: {ok}; max (P - lo)/lo = {float(worst) if worst is not None else float('nan'):+.3e}")
    return ok


def read_dfs(path):
    c = {}
    with open(path) as fh:
        for line in fh:
            w = line.split()
            if w and w[0] == 'EXT':
                L, e = int(w[1]), int(w[2])
                c[e] = {int(t.split(':')[0]): int(t.split(':')[1]) for t in w[3:]}
    return L, c


def poly(c, emax, x):
    """2x sum_{e<=emax} sum_m c[e][m] x^m: bridges whose strip part has vertical extent <= emax."""
    return 2 * x * sum(cnt * x ** m for e in c if e <= emax for m, cnt in c[e].items())


def cmd_series(spath, dfs):
    ser = {}
    with open(spath) as fh:
        for line in fh:
            w = line.split()
            if w and w[0] == 'SERIES':
                ser[int(w[1])] = [0] + [int(t) for t in w[2:]]
    ok, n = True, 0
    for f in dfs:
        L, c = read_dfs(f)
        H = max(c)
        if L not in ser:
            continue
        N = min(len(ser[L]) - 1, H + 1)        # walks of length m <= H have extent <= H: complete
        mine = [2 * sum(c[e].get(nn - 1, 0) for e in c) for nn in range(1, N + 1)]
        good = mine == ser[L][1:N + 1]
        ok &= good
        n += 1
        print(f"series L={L} n<={N}: TM {ser[L][1:N + 1]} DFS {mine} equal: {good}")
    print(f"series: {n} spans compared, all equal: {ok}")
    return ok and n > 0


def cmd_sandwich(dfsdir, files):
    ok, n0, n = True, 0, 0
    for f in files:
        L, H = (int(t) for t in re.findall(r'L(\d+)_H(\d+)', os.path.basename(f))[0])
        _, c = read_dfs(os.path.join(dfsdir, f'dfs_{L}_{H}.txt'))
        x = None
        with open(f) as fh:
            for line in fh:
                w = line.split('#')[0].split()
                if not w:
                    continue
                if w[0] == 'XB':
                    x = Fraction(float.fromhex(w[2]))
                    continue
                K, P, R = int(w[2]), hx(w[3]), int(w[4])
                up = poly(c, R, x)
                good = P <= up
                n += 1
                if K == 0:
                    lo = poly(c, R - 1, x)
                    good &= lo <= P
                    n0 += 1
                    if R == H or not good:
                        print(f"L={L} R={R} x={float(x):.6f} K=0: poly(e<={R - 1}) {float(lo):.12e} <= beam "
                              f"{float(P):.12e} <= poly(e<={R}) {float(up):.12e}: {good}")
                elif not good:
                    print(f"L={L} R={R} x={float(x):.6f} K={K}: beam {float(P):.12e} > poly(e<={R}) {float(up):.12e}")
                ok &= good
    print(f"sandwich: {n} beam values ({n0} with K = 0), all within the DFS bounds: {ok}")
    return ok and n > 0


def main():
    m = sys.argv[1]
    if m == 'beamoff':
        r = cmd_beamoff(sys.argv[2], sys.argv[3])
    elif m == 'bcert':
        r = cmd_bcert(sys.argv[2:])
    elif m == 'series':
        r = cmd_series(sys.argv[2], sorted(glob.glob(sys.argv[3])) if len(sys.argv) == 4 and '*' in sys.argv[3] else sys.argv[3:])
    elif m == 'sandwich':
        r = cmd_sandwich(sys.argv[2], sys.argv[3:])
    else:
        raise SystemExit(__doc__)
    print('ALL OK' if r else 'FAILURE')
    sys.exit(0 if r else 1)


if __name__ == '__main__':
    main()
