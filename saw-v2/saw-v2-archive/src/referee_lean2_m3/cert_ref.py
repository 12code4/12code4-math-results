#!/usr/bin/env python3
"""Referee's own exact checker for the Theorem M bridge certificates (machine 3, 2026-11-27).

Written from the definitions (notes/lower-bound-opus.md Theorem 1, Lemma 2, Lemma 4; Theorem M of Entry 23 and
Theorem B' of notes/kagome-beam-2026-11-claude.md), not from the committed checkers:

  * every span W < Wmax enters through a CERT line  i W j Plo Phi chi theta:
        B_W^{ij}(x) in [Plo, Phi + chi*theta/(1-theta)],  0 <= theta < 1, 0 <= Plo <= Phi, chi >= 0;
  * the top span W = Wmax enters only through LOW lines (lower bounds), and no other span may;
  * completeness: from the lattice file alone, B_W^{ij} > 0 iff the quotient of the strip
        {v : h(v_i) < h(v) <= h(v_i) + W}  by the height-preserving translations (a finite graph) has a path from a
    neighbour of v_i to a class-j vertex at height h(v_i) + W (a lifted walk loop-erases to a bridge; conversely a
    bridge projects to such a path).  Every positive (i, W < Wmax, j) must have a CERT line, and no CERT line may
    exist for a structurally zero key;
  * naive interval renewal of (I - A)(I + B) = I:
        A_W^lo = B_W^lo - sum_{0<W'<W} A_{W'}^hi B_{W-W'}^hi,   A_W^hi = B_W^hi - sum max(A_{W'}^lo, 0) B_{W-W'}^lo,
    M = sum_W max(A_W^lo, 0);  M v >= v exactly with v >= 0, v != 0  =>  rho(sum_W A_W(x)) >= 1  =>  mu >= 1/x.
  * robustness ("naive reserve"): the largest delta = m 2^-60 found by bisection such that the check still holds
    when every lower end is multiplied by (1 - delta) and every upper end by (1 + delta).

Usage: cert_ref.py CERTFILE LATFILE [--height HA,HB] [--reserve] [--startfiles GLOB]
"""
import sys, re, glob, math, time
from fractions import Fraction
from collections import deque


def hexf(s):
    return Fraction(float.fromhex(s))


def parse(path):
    xc, cert, low, V, hdr = None, {}, {}, {}, None
    for line in open(path, encoding='utf-8'):
        t = line.split()
        if not t:
            continue
        if t[0] == 'XC':
            if xc is not None and hexf(t[1]) != xc:
                raise SystemExit('FAIL: two different XC lines')
            xc = hexf(t[1])
        elif t[0] == 'CERT':
            k = (int(t[1]), int(t[2]), int(t[3]))
            if k in cert:
                raise SystemExit(f'FAIL: duplicate CERT {k}')
            cert[k] = tuple(hexf(z) for z in t[4:8])
        elif t[0] == 'LOW':
            k = (int(t[1]), int(t[2]), int(t[3]))
            if k in low:
                raise SystemExit(f'FAIL: duplicate LOW {k}')
            low[k] = hexf(t[4])
        elif t[0] == 'V':
            V[int(t[1])] = Fraction(t[2])
        elif line.startswith('# bridges_per:'):
            hdr = line
    return xc, cert, low, V, hdr


def read_lat(path):
    tok = open(path).read().split()
    it = iter(tok)
    N, C = int(next(it)), int(next(it))
    cls = {}
    pos, nbr = [], []
    for c in range(C):
        px, py, d = int(next(it)), int(next(it)), int(next(it))
        pos.append((px, py))
        nbr.append([(int(next(it)), int(next(it))) for _ in range(d)])
        cls[(px % N, py % N)] = c
    return N, C, pos, nbr, cls


def positive_keys(lat, HA, HB, off, Wmax):
    """set of (i, W, j), W <= Wmax, with B_W^{ij} > 0, by BFS on the quotient strip"""
    N, C, pos, nbr, cls = lat
    g = math.gcd(HA, HB)
    tx, ty = -N * (HB // g), N * (HA // g)
    if tx < 0 or (tx == 0 and ty < 0):
        tx, ty = -tx, -ty

    def canon(x, y):
        if tx:
            k = x // tx
        else:
            k = y // ty
        return (x - k * tx, y - k * ty)

    def c_of(x, y):
        return cls.get((x % N, y % N))

    def h(x, y):
        return HA * x + HB * y + off[c_of(x, y)]

    pos_keys = set()
    for i in range(C):
        x0, y0 = pos[i]
        h0 = h(x0, y0)
        for W in range(1, Wmax + 1):
            seen, dq = set(), deque()
            for dx, dy in nbr[i]:
                x1, y1 = x0 + dx, y0 + dy
                if h0 < h(x1, y1) <= h0 + W:
                    q = canon(x1, y1)
                    if q not in seen:
                        seen.add(q); dq.append(q)
            while dq:
                x, y = dq.popleft()
                c = c_of(x, y)
                if h(x, y) == h0 + W:
                    pos_keys.add((i, W, c))
                for dx, dy in nbr[c]:
                    x1, y1 = x + dx, y + dy
                    if h0 < h(x1, y1) <= h0 + W:
                        q = canon(x1, y1)
                        if q not in seen:
                            seen.add(q); dq.append(q)
    return pos_keys


def renewal(X, cert, low, cls, Wmax, delta=Fraction(0)):
    Blo, Bhi = {}, {}
    for k, (Plo, Phi, chi, th) in cert.items():
        Blo[k] = Plo * (1 - delta)
        Bhi[k] = (Phi + chi * th / (1 - th)) * (1 + delta)
    for k, v in low.items():
        Blo[k] = v * (1 - delta)
    Z = Fraction(0)
    Alo, Ahi = {}, {}
    for W in range(1, Wmax + 1):
        for i in cls:
            for j in cls:
                lo = Blo.get((i, W, j), Z)
                hi = Bhi.get((i, W, j), Z) if W < Wmax else None
                for W1 in range(1, W):
                    for k in cls:
                        ah = Ahi.get((i, W1, k), Z)
                        if ah:
                            bh = Bhi.get((k, W - W1, j), Z)
                            if bh:
                                lo -= ah * bh
                        if hi is not None:
                            al = Alo.get((i, W1, k), Z)
                            if al > 0:
                                bl = Blo.get((k, W - W1, j), Z)
                                if bl:
                                    hi -= al * bl
                Alo[(i, W, j)] = lo
                if hi is not None:
                    if hi < 0:
                        raise SystemExit(f'FAIL: A^hi < 0 at {(i, W, j)}: inconsistent brackets')
                    Ahi[(i, W, j)] = hi
    M = [[sum((max(Alo[(a, W, b)], Z) for W in range(1, Wmax + 1)), Z) for b in cls] for a in cls]
    nneg = sum(1 for k, v in Alo.items() if v < 0)
    return M, nneg


def perron_vec(M, iters=4000):
    n = len(M)
    Mf = [[float(z) for z in r] for r in M]
    v = [1.0] * n
    for _ in range(iters):
        w = [v[a] + sum(Mf[a][b] * v[b] for b in range(n)) for a in range(n)]
        s = max(w)
        v = [z / s for z in w]
    return [Fraction(round(z * 2 ** 62), 2 ** 62) for z in v]


def check_vec(M, v):
    n = len(M)
    if not all(z >= 0 for z in v) or not any(z > 0 for z in v):
        return False, None
    Mv = [sum(M[a][b] * v[b] for b in range(n)) for a in range(n)]
    ok = all(Mv[a] >= v[a] for a in range(n))
    ratio = min(Mv[a] / v[a] for a in range(n) if v[a] > 0)
    return ok, ratio


def main():
    a = sys.argv[1:]
    path, latp = a[0], a[1]
    do_res = '--reserve' in a
    sf = a[a.index('--startfiles') + 1] if '--startfiles' in a else None
    t0 = time.time()
    X, cert, low, V, hdr = parse(path)
    print(f'== {path}')
    if X is None:
        raise SystemExit('FAIL: no XC line')
    lat = read_lat(latp)
    m = re.search(r'h=(-?\d+)x\+(-?\d+)y off=([-\d,]+)', hdr or '')
    if m:
        HA, HB = int(m.group(1)), int(m.group(2))
        off = [int(z) for z in m.group(3).split(',')]
    elif '--height' in a:   # the certificate files under review carry no '# bridges_per:' line; take h from the start files
        HA, HB = (int(z) for z in a[a.index('--height') + 1].split(','))
        off = [0] * lat[1]
        print(f'   (no header line in the file; heights h = {HA}x + {HB}y, offsets 0 from the command line)')
    else:
        raise SystemExit('FAIL: no bridges_per header line (lattice heights unknown); pass --height HA,HB')
    N, C = lat[0], lat[1]
    cls = list(range(C))
    Wmax = max(W for (_, W, _) in list(cert) + list(low))
    print(f'   x = {X.numerator}/{X.denominator};  1/x = {float(1 / X):.15f};  Wmax = {Wmax}; C = {C}; {len(cert)} CERT + {len(low)} LOW')
    # structure of the data
    if {W for (_, W, _) in low} != {Wmax}:
        raise SystemExit('FAIL: LOW lines not exactly the top span')
    if any(W >= Wmax for (_, W, _) in cert):
        raise SystemExit('FAIL: CERT line at the top span')
    maxth, maxw = 0, 0.0
    for k, (Plo, Phi, chi, th) in cert.items():
        if not (0 <= th < 1 and 0 <= Plo <= Phi and chi >= 0):
            raise SystemExit(f'FAIL: bad CERT values {k}')
        maxth = max(maxth, th)
        hi = Phi + chi * th / (1 - th)
        if hi > 0:
            maxw = max(maxw, float((hi - Plo) / hi))
    for k, v in low.items():
        if v < 0:
            raise SystemExit(f'FAIL: negative LOW {k}')
    print(f'   max theta = {float(maxth):.6f};  max relative bracket width = {maxw:.3e}')
    # completeness from the lattice geometry
    P = positive_keys(lat, HA, HB, off, Wmax)
    missing = sorted(k for k in P if k[1] < Wmax and k not in cert)
    spurious = sorted(k for k in list(cert) + list(low) if k not in P)
    lowmiss = sorted(k for k in P if k[1] == Wmax and k not in low)
    zero_starts = [i for i in cls if not any(k[0] == i for k in P)]
    print(f'   completeness: {len([k for k in P if k[1] < Wmax])} positive keys below Wmax, missing CERT {len(missing)}, '
          f'spurious lines {len(spurious)}; structurally zero start classes {zero_starts}; top-span keys without LOW: {len(lowmiss)}')
    if missing or spurious:
        print('   missing', missing[:10], 'spurious', spurious[:10])
        raise SystemExit('FAIL: completeness')
    # cert file = union of the start files?
    if sf:
        sc, sl, sx = {}, {}, set()
        for f in sorted(glob.glob(sf)):
            x2, c2, l2, _, _ = parse(f)
            sx.add(x2)
            for k, v in c2.items():
                if k in sc and sc[k] != v:
                    raise SystemExit(f'FAIL: start files disagree at {k}')
                sc[k] = v
            sl.update(l2)
        same = sx == {X} and sc == cert and sl == low
        print(f'   certificate lines == union of the start files ({sf}): {same}')
        if not same:
            raise SystemExit('FAIL: certificate file differs from its start files')
    # renewal and Collatz-Wielandt
    M, nneg = renewal(X, cert, low, cls, Wmax)
    v = perron_vec(M)
    ok, ratio = check_vec(M, v)
    print(f'   naive renewal: A^lo < 0 entries {nneg}; own vector: M v >= v exactly: {ok}; min (Mv)_a/v_a - 1 = {float(ratio - 1):.6e}')
    if V:
        vf = [V.get(c, Fraction(0)) for c in cls]
        ok2, r2 = check_vec(M, vf)
        print(f'   file vector V: M V >= V exactly: {ok2}; min ratio - 1 = {float(r2 - 1) if r2 is not None else None}')
    if not ok:
        raise SystemExit('   >>> FAILS')
    b = 1 / X
    f9 = Fraction(math.floor(b * 10 ** 9), 10 ** 9)
    print(f'   >>> HOLDS: mu >= 1/x = {b.numerator}/{b.denominator} >= {f9.numerator}/{f9.denominator} = {float(f9):.9f}')
    if do_res:
        lo_m, hi_m = 0, 1 << 50          # delta = m * 2^-60
        while hi_m - lo_m > max(1, hi_m >> 6):
            mid = (lo_m + hi_m) // 2
            d = Fraction(mid, 1 << 60)
            Md, _ = renewal(X, cert, low, cls, Wmax, d)
            okd, _ = check_vec(Md, perron_vec(Md))
            if okd:
                lo_m = mid
            else:
                hi_m = mid
        print(f'   naive reserve: holds at delta = {lo_m / 2 ** 60:.3e}, fails at {hi_m / 2 ** 60:.3e} '
              f'({lo_m / 2 ** 60 / maxw:.1f}x the max bracket width)')
    print(f'   ({time.time() - t0:.1f}s)')


if __name__ == '__main__':
    main()
