"""Exact post-processing for bridges_per.c (periodic lattices with vertex classes).

Theorem (notes/arch-lower-opus.md, Theorem M): let B_W^{ij}(x) be the generating function of bridges of
span W from the class-i representative ending in class j, A_W^{ij}(x) that of irreducible ones.  Then
  B_W = A_W + sum_{0<W'<W} A_{W'} B_{W-W'}      (matrix renewal, exact),
and if  rho( sum_{W<=Wmax} A_W(x) ) >= 1  then  mu >= 1/x.

Input: the CERT / LOW / XC lines of `bper ... --run` or `--cert`:
  CERT i W j Plo Phi chi theta   (spans W < Wmax: B in [Plo, Phi + chi*theta/(1-theta)])
  LOW  i W j Plo                 (top span: lower end only)
All numbers are hex doubles, converted exactly to Fractions.  Interval matrix recursion in exact
rationals; At = sum_W max(A_W^lo, 0); certificate: a rational vector v >= 0, v != 0 with At v >= v
(Collatz-Wielandt), which gives rho(At) >= 1.

Also: `--scalar i` checks the scalar (one-class) Kesten criterion restricted to class-i-to-class-i bridges
(Jensen's convention on the honeycomb); `dual` mode does float Newton steps from DB lines (validation).

Usage:
  python bridges_per_post.py post OUT.txt [--cert-out FILE] [--scalar I] [--zero-starts I,J]
  python bridges_per_post.py dual OUT.txt [--scalar I] [--wmax W]
"""
import argparse
import math
import sys
from fractions import Fraction


def check(cond, info):
    """Explicit certificate check: unlike assert, not stripped by python -O."""
    if not cond:
        raise ValueError(f'certificate check failed: {info!r}')


def hexf(s):
    return Fraction(float.fromhex(s))


def parse(path):
    rec = {'xc': None, 'cert': {}, 'low': {}, 'db': {}}
    with open(path, encoding='utf-8', errors='replace') as fh:
        for line in fh:
            t = line.split()
            if not t:
                continue
            if t[0] == 'XC':
                rec['xc'] = hexf(t[1])
                rec['xc_hex'] = t[1]
            elif t[0] == 'CERT':
                i, W, j = int(t[1]), int(t[2]), int(t[3])
                rec['cert'][(i, W, j)] = tuple(hexf(z) for z in t[4:8])
            elif t[0] == 'LOW':
                i, W, j = int(t[1]), int(t[2]), int(t[3])
                rec['low'][(i, W, j)] = hexf(t[4])
            elif t[0] == 'DB':
                i, W, j = int(t[1]), int(t[2]), int(t[3])
                rec['db'][(i, W, j)] = (float(t[4]), float(t[5]))
            elif t[0].startswith('# bridges_per:'):
                pass
    return rec


def classes_of(keys):
    cl = set()
    for (i, W, j) in keys:
        cl.add(i); cl.add(j)
    return sorted(cl)


def perron(M, iters=5000):
    n = len(M)
    v = [1.0] * n
    lam = 0.0
    for _ in range(iters):
        w = [v[a] + sum(M[a][b] * v[b] for b in range(n)) for a in range(n)]   # shifted: (I+M) v
        s = sum(w)
        v = [z / s for z in w]
    Mv = [sum(M[a][b] * v[b] for b in range(n)) for a in range(n)]
    lam = max(Mv[a] / v[a] for a in range(n) if v[a] > 0)
    return lam, v


def check_complete(keys, cls, Wmax, zero_starts=()):
    """Missing rows are read as B = 0, and B^hi enters A^lo with a minus sign, so a row that is
    absent by accident at a span W < Wmax would make the certificate unsound.  Require:
      (a) every class with no rows as a start is declared structurally zero (--zero-starts), e.g. a
          local maximum of the height h, from which no bridge starts (4.6.12 classes 0, 1);
      (b) a declared class really has no rows as a start.
    Spans with no row from a start class are legitimate (height congruences: h_j = h_i + W mod g), so
    this is a necessary check only, not the full height-lattice completeness test (every (i, W, j) with
    h_j = h_i + W mod g present), which needs the lattice geometry; the ledger checker runs that one."""
    zs = set(zero_starts)
    starts = {i for (i, _, _) in keys}
    for c in cls:
        if c not in starts and c not in zs:
            raise SystemExit(f'ERROR: class {c} has no rows as a start; declare it with --zero-starts if structurally zero')
    for c in zs:
        if c in starts:
            raise SystemExit(f'ERROR: --zero-starts class {c} has rows as a start')


def certify(rec, scalar=None, zero_starts=()):
    X = rec['xc']
    keys = list(rec['cert']) + list(rec['low'])
    Wmax = max(W for (_, W, _) in keys)
    cls = classes_of(keys)
    if scalar is None:
        check_complete(keys, cls, Wmax, zero_starts)
    tops = {W for (_, W, _) in rec['low']}
    check(tops == {Wmax}, 'LOW lines must be exactly the top span')
    Blo, Bhi, thetas = {}, {}, []
    for (i, W, j), (Plo, Phi, chi, th) in rec['cert'].items():
        check(W < Wmax, 'W < Wmax')
        check(0 <= th < 1, ('theta >= 1', i, W, j))
        check(Plo <= Phi, 'Plo <= Phi')
        Blo[(i, W, j)] = Plo
        Bhi[(i, W, j)] = Phi + chi * th / (1 - th)
        thetas.append(th)
    for (i, W, j), Plo in rec['low'].items():
        Blo[(i, W, j)] = Plo
    Z = Fraction(0)
    if scalar is not None:
        cls = [scalar]
    Alo, Ahi = {}, {}
    for W in range(1, Wmax + 1):
        for i in cls:
            for j in cls:
                lo = Blo.get((i, W, j), Z)
                hi = Bhi.get((i, W, j), Z) if W < Wmax else None
                for W1 in range(1, W):
                    for k in cls:
                        a_hi, a_lo = Ahi.get((i, W1, k), Z), max(Alo.get((i, W1, k), Z), Z)
                        if W - W1 < Wmax:
                            lo -= a_hi * Bhi.get((k, W - W1, j), Z)
                            if hi is not None:
                                hi -= a_lo * Blo.get((k, W - W1, j), Z)
                Alo[(i, W, j)] = lo
                if hi is not None:
                    Ahi[(i, W, j)] = hi
    n = len(cls)
    At = [[sum(max(Alo[(cls[a], W, cls[b])], Z) for W in range(1, Wmax + 1)) for b in range(n)] for a in range(n)]
    lam, vf = perron([[float(z) for z in row] for row in At])
    # rational certificate vector: round the float Perron vector to 2^-60 multiples, keep it >= 0
    v = [Fraction(round(z * 2 ** 60), 2 ** 60) for z in vf]
    Av = [sum(At[a][b] * v[b] for b in range(n)) for a in range(n)]
    ok = any(z > 0 for z in v) and all(z >= 0 for z in v) and all(Av[a] >= v[a] for a in range(n))
    ratio = min((Av[a] / v[a] for a in range(n) if v[a] > 0), default=Fraction(0))
    return dict(X=X, Wmax=Wmax, cls=cls, At=At, v=v, ok=ok, ratio=ratio, lam=lam, Alo=Alo, Ahi=Ahi,
                Blo=Blo, Bhi=Bhi, maxtheta=max(thetas) if thetas else None, bound=1 / X)


def floor9(q):
    return math.floor(q * 10 ** 9) / 10 ** 9


def widths(res):
    w = 0.0
    for k, hi in res['Bhi'].items():
        lo = res['Blo'][k]
        if hi > 0:
            w = max(w, float((hi - lo) / hi))
    return w


def cmd_post(a):
    rec = parse(a.out)
    zs = [int(z) for z in a.zero_starts.split(',')] if a.zero_starts else []
    res = certify(rec, a.scalar, zs)
    X = res['X']
    print(f"# x_c = {rec['xc_hex']} = {X.numerator}/{X.denominator}")
    print(f"# Wmax = {res['Wmax']}, classes = {res['cls']}, max theta = {float(res['maxtheta']) if res['maxtheta'] is not None else None}")
    print(f"# max relative width of certified B brackets: {widths(res):.3e}")
    print(f"# float rho(At^lo) = {res['lam']:.15f}; exact min_a (At v)_a / v_a = {float(res['ratio']):.15f}")
    if res['ok']:
        b = res['bound']
        print(f"CERTIFIED: At^lo v >= v exactly  =>  rho >= 1  =>  mu >= 1/x_c = {b.numerator}/{b.denominator} = {float(b):.12f} >= {floor9(b):.9f}")
    else:
        print("NOT CERTIFIED (At^lo v >= v fails)")
    if a.cert_out:
        with open(a.cert_out, 'w', encoding='utf-8') as fh:
            fh.write(f"# Certificate (bridges_per_post.py): rho(sum_W A_W^lo(x_c)) >= 1 => mu >= 1/x_c\n")
            fh.write(f"# source {a.out}; x_c = {rec['xc_hex']}\n")
            for line in open(a.out, encoding='utf-8', errors='replace'):
                if line.startswith(('XC', 'CERT', 'LOW', '# bridges_per')):
                    fh.write(line)
            fh.write('# rational Perron certificate vector v (At^lo v >= v):\n')
            for c, z in zip(res['cls'], res['v']):
                fh.write(f"V {c} {z.numerator}/{z.denominator}\n")
            fh.write(f"# result: {'CERTIFIED' if res['ok'] else 'FAILED'} mu >= {floor9(res['bound']):.9f}\n")
    return 0 if res['ok'] else 1


def dual_root(db, scalar=None, Wmax=None):
    """float: rho(At(x)) and d rho/dx from DB lines (B and dB at one x)."""
    keys = list(db)
    if Wmax is None:
        Wmax = max(W for (_, W, _) in keys)
    cls = classes_of(keys) if scalar is None else [scalar]
    A, dA = {}, {}
    for W in range(1, Wmax + 1):
        for i in cls:
            for j in cls:
                v, dv = db.get((i, W, j), (0.0, 0.0))
                for W1 in range(1, W):
                    for k in cls:
                        a, da = A[(i, W1, k)], dA[(i, W1, k)]
                        b, dbb = db.get((k, W - W1, j), (0.0, 0.0))
                        v -= a * b
                        dv -= da * b + a * dbb
                A[(i, W, j)], dA[(i, W, j)] = v, dv
    n = len(cls)
    At = [[sum(A[(cls[p], W, cls[q])] for W in range(1, Wmax + 1)) for q in range(n)] for p in range(n)]
    dAt = [[sum(dA[(cls[p], W, cls[q])] for W in range(1, Wmax + 1)) for q in range(n)] for p in range(n)]
    lam, v = perron(At)
    _, u = perron([list(r) for r in zip(*At)])
    num = sum(u[p] * dAt[p][q] * v[q] for p in range(n) for q in range(n))
    den = sum(u[p] * v[p] for p in range(n))
    return lam, num / den


def cmd_dual(a):
    rec = parse(a.out)
    x = None
    for line in open(a.out, encoding='utf-8', errors='replace'):
        if line.startswith('RHO x='):
            x = float(line.split()[1][2:])
    lam, d = dual_root(rec['db'], a.scalar, a.wmax)
    xn = x - (lam - 1) / d
    print(f"x={x!r} rho={lam:.15f} drho={d:.10g} newton x={xn!r} 1/x={1/xn:.9f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['post', 'dual'])
    ap.add_argument('out')
    ap.add_argument('--cert-out', default=None)
    ap.add_argument('--scalar', type=int, default=None)
    ap.add_argument('--wmax', type=int, default=None)
    ap.add_argument('--zero-starts', default='', help='comma-separated classes from which no bridge starts (structurally zero rows)')
    a = ap.parse_args()
    sys.exit(cmd_post(a) if a.cmd == 'post' else cmd_dual(a))


if __name__ == '__main__':
    main()
