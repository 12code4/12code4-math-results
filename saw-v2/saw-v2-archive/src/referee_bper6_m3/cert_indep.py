"""Independent exact checker for the bper6 phase-2 certificates (referee, 2026-11-27).

Written from scratch from Theorem M (notes/arch-lower-opus.md section 2); imports nothing from the repository.

What it checks, for one certificate file CERT (lines XC / CERT / LOW / V / '# bridges_per:'):
 1. Structure: one XC; CERT lines only at spans W < Wmax, LOW lines only at Wmax; 0 <= Plo <= Phi, chi >= 0,
    0 <= theta < 1.  Bracket of a CERT line: [Plo, Phi + chi*theta/(1-theta)] (exact).
 2. Union: with --starts FILES, the XC/CERT/LOW lines of CERT equal the union of those of the start files.
 3. Completeness from the lattice alone (--lat): a bridge of span W from class i to class j exists iff, in the
    strip {h0 < h <= h0 + W} plus the start vertex, some class-j vertex at height h0 + W is reachable from the
    start (a walk loop-erases to a SAW with the same ends inside the strip).  The strip is finite modulo the
    translation t0 in N Z^2 with phi(t0) = 0, so a BFS on the quotient decides it.  Every reachable key with
    W < Wmax must have a CERT line; no line may sit on an unreachable key (an unreachable key with a line would be
    harmless only if its lower end is 0; it is reported in any case).  A missing key is read as B = 0, which is
    exactly why this test matters: B^hi enters A^lo with a minus sign.
 4. Final steps, all exact (fractions.Fraction):
    - left renewal  B_W = A_W + sum_{0<W'<W} A_W' B_{W-W'}      (first irreducible piece),
    - right renewal B_W = A_W + sum_{0<W'<W} B_W' A_{W-W'}      (last irreducible piece; same unique
      factorisation, grouped by the last renewal point) -- a second, differently rounded interval recursion;
    - centered (resolvent) step: G = (I+B)^{-1} = I - A mod z^Wmax; with the midpoint Bt and radius R of the
      brackets, G - Gt = G (Bt - B) Gt, so |G_W - Gt_W| <= D_W = sum_{a+b+c=W, b>=1} (|Gt_a| + D_a) R_b |Gt_c|,
      A_W in [At_W - D_W, At_W + D_W] (W < Wmax), and A_Wmax >= B^lo_Wmax - sum (At + D)_W' B^hi_{Wmax-W'}.
      The error terms are rounded upward to a 2^-GRID dyadic grid (valid: they are upper bounds).
    In each case M = sum_W max(A^lo_W, 0) <= sum_W A_W, and M v >= v for some v >= 0, v != 0 gives
    rho(M) >= 1, hence mu >= 1/x (Theorem M).  v: my own float Perron vector rounded to 2^-50, and the file's V.
 5. Reserves: the largest delta such that the conclusion survives replacing every bracket [lo, hi] by
    [lo (1 - delta), hi (1 + delta)] (top span: lo (1 - delta)), with v fixed (my Perron vector); bisection in
    log scale, reported against the maximal relative bracket width.
Usage: python3 cert_indep.py CERT [--starts F ...] [--lat LATFILE] [--reserve] [--grid 300]
"""
import argparse
import math
from fractions import Fraction as F

Z = F(0)


def hexf(s):
    return F(float.fromhex(s))


def parse(fn):
    xc, cert, low, V, hdr = [], {}, {}, {}, None
    for line in open(fn, encoding='utf-8', errors='replace'):
        t = line.split()
        if not t:
            continue
        if t[0] == 'XC':
            xc.append(t[1])
        elif t[0] == 'CERT':
            k = (int(t[1]), int(t[2]), int(t[3]))
            if k in cert:
                raise SystemExit(f'duplicate CERT {k} in {fn}')
            cert[k] = tuple(t[4:8])
        elif t[0] == 'LOW':
            k = (int(t[1]), int(t[2]), int(t[3]))
            if k in low:
                raise SystemExit(f'duplicate LOW {k} in {fn}')
            low[k] = t[4]
        elif t[0] == 'V':
            a, b = t[2].split('/')
            V[int(t[1])] = F(int(a), int(b))
        elif line.startswith('# bridges_per:') and hdr is None:
            hdr = line.strip()
    return xc, cert, low, V, hdr


# ---------------------------------------------------------------- completeness
def read_lat(fn):
    tok = open(fn).read().split()
    N, C = int(tok[0]), int(tok[1])
    p = 2
    pos, nbr = [], []
    for c in range(C):
        x, y, d = int(tok[p]), int(tok[p + 1]), int(tok[p + 2])
        p += 3
        e = []
        for k in range(d):
            e.append((int(tok[p]), int(tok[p + 1])))
            p += 2
        pos.append((x, y))
        nbr.append(e)
    cl = {pq: c for c, pq in enumerate(pos)}
    return N, C, pos, nbr, cl


def parse_hdr(hdr):
    d = {}
    for f in hdr.split()[2:]:
        if '=' in f:
            k, v = f.split('=', 1)
            d[k] = v

    def lin(s):   # "1x+-1y"
        a, b = s.split('x+')
        return int(a), int(b[:-1])
    return lin(d['h']), [int(z) for z in d['off'].split(',')], lin(d['s'])


def reachable_keys(latfn, hdr, Wmax):
    N, C, pos, nbr, cl = read_lat(latfn)
    (HA, HB), off, (SC, SD) = parse_hdr(hdr)
    g = math.gcd(HA, HB)
    t0 = (N * HB // g, -N * HA // g)
    st0 = SC * t0[0] + SD * t0[1]
    assert st0 != 0 and HA * t0[0] + HB * t0[1] == 0

    def cls(v):
        return cl[(v[0] % N, v[1] % N)]

    def h(v):
        return HA * v[0] + HB * v[1] + off[cls(v)]

    def canon(v):
        k = (SC * v[0] + SD * v[1]) // st0
        return (v[0] - k * t0[0], v[1] - k * t0[1])

    keys = set()
    for i in range(C):
        v0 = pos[i]
        h0 = h(v0)
        for W in range(1, Wmax + 1):
            seen = {canon(v0)}
            stack = [v0]
            while stack:
                v = stack.pop()
                for (dx, dy) in nbr[cls(v)]:
                    u = (v[0] + dx, v[1] + dy)
                    hu = h(u)
                    if not (h0 < hu <= h0 + W):
                        continue
                    cu = canon(u)
                    if cu in seen:
                        continue
                    seen.add(cu)
                    stack.append(u)
                    if hu == h0 + W:
                        keys.add((i, W, cls(u)))
    return keys, C


# ---------------------------------------------------------------- matrices
def zeros(n):
    return [[Z] * n for _ in range(n)]


def mm(X, Y):
    n = len(X)
    Yt = list(zip(*Y))
    return [[sum((X[a][k] * Yt[b][k] for k in range(n) if X[a][k] and Yt[b][k]), Z) for b in range(n)] for a in range(n)]


def madd(X, Y, s=1):
    return [[X[a][b] + s * Y[a][b] for b in range(len(X))] for a in range(len(X))]


def pos_part(X):
    return [[z if z > 0 else Z for z in r] for r in X]


def ceil_grid(X, grid):
    q = 1 << grid
    return [[F(-((-z.numerator * q) // z.denominator), q) for z in r] for r in X]


def boxes(cert, low, Wmax, n, delta=Z):
    Blo = {W: zeros(n) for W in range(1, Wmax + 1)}
    Bhi = {W: zeros(n) for W in range(1, Wmax)}
    for (i, W, j), (plo, phi, chi, th) in cert.items():
        Blo[W][i][j] = plo * (1 - delta)
        Bhi[W][i][j] = (phi + chi * th / (1 - th)) * (1 + delta)
    for (i, W, j), lo in low.items():
        Blo[W][i][j] = lo * (1 - delta)
    return Blo, Bhi


def naive(Blo, Bhi, Wmax, n, side):
    Alo, Ahi = {}, {}
    for W in range(1, Wmax + 1):
        lo = [r[:] for r in Blo[W]]
        hi = [r[:] for r in Bhi[W]] if W < Wmax else None
        for W1 in range(1, W):
            if side == 'left':      # A_W1 B_{W-W1}
                lo = madd(lo, mm(Ahi[W1], Bhi[W - W1]), -1)
                if hi is not None:
                    hi = madd(hi, mm(pos_part(Alo[W1]), Blo[W - W1]), -1)
            else:                   # B_W1 A_{W-W1}
                lo = madd(lo, mm(Bhi[W1], Ahi[W - W1]), -1)
                if hi is not None:
                    hi = madd(hi, mm(Blo[W1], pos_part(Alo[W - W1])), -1)
        Alo[W] = lo
        if hi is not None:
            Ahi[W] = hi
    return Alo


class Centered:
    def __init__(self, Blo, Bhi, Wmax, n, grid):
        self.Wmax, self.n, self.grid = Wmax, n, grid
        self.Bt = {W: [[(Blo[W][a][b] + Bhi[W][a][b]) / 2 for b in range(n)] for a in range(n)] for W in range(1, Wmax)}
        self.R0 = {W: [[(Bhi[W][a][b] - Blo[W][a][b]) / 2 for b in range(n)] for a in range(n)] for W in range(1, Wmax)}
        self.Bhi0 = Bhi
        G = {0: [[F(int(a == b)) for b in range(n)] for a in range(n)]}
        for W in range(1, Wmax):
            S = zeros(n)
            for b in range(1, W + 1):
                S = madd(S, mm(self.Bt[b], G[W - b]))
            G[W] = [[-z for z in r] for r in S]
        self.G = G
        self.absG = {W: ceil_grid([[abs(z) for z in r] for r in G[W]], grid) for W in G}

    def alo(self, Blo_top, delta):
        n, Wmax, grid = self.n, self.Wmax, self.grid
        R = {W: ceil_grid([[self.R0[W][a][b] + delta * self.Bhi0[W][a][b] for b in range(n)] for a in range(n)], grid)
             for W in range(1, Wmax)}
        Bhi = {W: [[z * (1 + delta) for z in r] for r in self.Bhi0[W]] for W in range(1, Wmax)}
        E = {}
        for m in range(1, Wmax):
            S = zeros(n)
            for b in range(1, m + 1):
                S = madd(S, mm(R[b], self.absG[m - b]))
            E[m] = ceil_grid(S, grid)
        D = {0: zeros(n)}
        for W in range(1, Wmax):
            S = zeros(n)
            for a in range(0, W):
                S = madd(S, mm(madd(self.absG[a], D[a]), E[W - a]))
            D[W] = ceil_grid(S, grid)
        Alo = {}
        for W in range(1, Wmax):
            At = [[-z for z in r] for r in self.G[W]]
            Alo[W] = madd(At, D[W], -1)
        top = [r[:] for r in Blo_top]
        for W1 in range(1, Wmax):
            Aup = madd([[-z for z in r] for r in self.G[W1]], D[W1])
            top = madd(top, mm(Aup, Bhi[Wmax - W1]), -1)
        Alo[Wmax] = top
        return Alo


def total(Alo, Wmax, n):
    M = zeros(n)
    for W in range(1, Wmax + 1):
        M = madd(M, pos_part(Alo[W]))
    return M


def perron_float(M, iters=20000):
    n = len(M)
    Mf = [[float(z) for z in r] for r in M]
    v = [1.0] * n
    for _ in range(iters):
        w = [v[a] + sum(Mf[a][b] * v[b] for b in range(n)) for a in range(n)]
        s = max(w)
        v = [z / s for z in w]
    return [F(round(z * 2 ** 50), 2 ** 50) for z in v]


def cw(M, v):
    n = len(M)
    if not v or any(z < 0 for z in v) or not any(z > 0 for z in v):
        return False, None
    Mv = [sum(M[a][b] * v[b] for b in range(n)) for a in range(n)]
    ok = all(Mv[a] >= v[a] for a in range(n))
    ratio = min(Mv[a] / v[a] for a in range(n) if v[a] > 0)
    return ok, ratio


def reserve(test, lo=-60, hi=-2, steps=28):
    """largest delta = 2^e (bisection in e) with test(delta) True; test(0) must be True."""
    if test(F(2) ** hi):
        return F(2) ** hi
    if not test(F(2) ** lo):
        return Z
    a, b = float(lo), float(hi)
    for _ in range(steps):
        m = (a + b) / 2
        d = F(2 ** m).limit_denominator(1 << 80)
        if test(d):
            a = m
        else:
            b = m
    return F(2 ** a)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cert')
    ap.add_argument('--starts', nargs='*', default=[])
    ap.add_argument('--lat')
    ap.add_argument('--reserve', action='store_true')
    ap.add_argument('--grid', type=int, default=300)
    a = ap.parse_args()
    xcs, cs, ls, V, hdr = parse(a.cert)
    prob = []
    if len(xcs) != 1:
        prob.append(f'{len(xcs)} XC lines')
    xc = hexf(xcs[0])
    print(f'# file {a.cert}')
    print(f'# {hdr}')
    print(f'# XC {xcs[0]} = {xc.numerator}/{xc.denominator}')
    # union of start files
    if a.starts:
        uc, ul, ux = {}, {}, set()
        for fn in a.starts:
            x2, c2, l2, _, _ = parse(fn)
            ux |= set(x2)
            for k, v in c2.items():
                if k in uc and uc[k] != v:
                    prob.append(f'conflicting CERT {k} in start files')
                uc[k] = v
            for k, v in l2.items():
                if k in ul and ul[k] != v:
                    prob.append(f'conflicting LOW {k} in start files')
                ul[k] = v
        same = (uc == cs and ul == ls and ux == set(xcs))
        print(f'UNION {"OK" if same else "FAIL"}: {len(a.starts)} start files, {len(uc)} CERT + {len(ul)} LOW lines; '
              f'certificate {len(cs)} CERT + {len(ls)} LOW')
        if not same:
            prob.append('certificate != union of start files')
    cert = {k: tuple(hexf(z) for z in v) for k, v in cs.items()}
    low = {k: hexf(v) for k, v in ls.items()}
    Wmax = max(W for (_, W, _) in list(cert) + list(low))
    for k, (plo, phi, chi, th) in cert.items():
        if not (k[1] < Wmax and 0 <= plo <= phi and chi >= 0 and 0 <= th < 1):
            prob.append(f'bad CERT {k}')
    for k, v in low.items():
        if not (k[1] == Wmax and v >= 0):
            prob.append(f'bad LOW {k}')
    if a.lat:
        keys, C = reachable_keys(a.lat, hdr, Wmax)
        below = {k for k in keys if k[1] < Wmax}
        top = {k for k in keys if k[1] == Wmax}
        missing = sorted(below - set(cert))
        spurious = sorted((set(cert) - below) | (set(low) - top))
        print(f'COMPLETE {"OK" if not missing and not spurious else "FAIL"}: {len(below)} reachable keys W<Wmax '
              f'(all with CERT: {not missing}), {len(top)} reachable top keys ({len(top & set(low))} with LOW), '
              f'spurious lines {len(spurious)}; start classes with no bridge: {sorted(set(range(C)) - {k[0] for k in keys})}')
        if missing:
            prob.append(f'missing keys {missing[:5]}')
        if spurious:
            prob.append(f'spurious keys {spurious[:5]}')
    else:
        C = 1 + max(max(k[0], k[2]) for k in list(cert) + list(low))
    n = C
    Blo, Bhi = boxes(cert, low, Wmax, n)
    wid = max(float((Bhi[W][i][j] - Blo[W][i][j]) / Bhi[W][i][j]) for (i, W, j) in cert if Bhi[W][i][j] > 0)
    maxth = max(float(v[3]) for v in cert.values())
    print(f'# Wmax={Wmax} classes={n} CERT={len(cert)} LOW={len(low)} max theta={maxth:.4f} max rel width={wid:.3e}')
    res = {}
    Ml = total(naive(Blo, Bhi, Wmax, n, 'left'), Wmax, n)
    v = perron_float(Ml)
    for name in ('left', 'right', 'centered'):
        if name == 'centered':
            cen = Centered(Blo, Bhi, Wmax, n, a.grid)
            M = total(cen.alo(Blo[Wmax], Z), Wmax, n)
        else:
            M = Ml if name == 'left' else total(naive(Blo, Bhi, Wmax, n, 'right'), Wmax, n)
        ok, ratio = cw(M, v)
        okV, ratioV = cw(M, [V.get(c, Z) for c in range(n)]) if V else (None, None)
        res[name] = ok
        print(f'STEP {name:8s}: M v >= v with my v: {ok} (min ratio - 1 = {float(ratio - 1):.4e}); '
              f'with the file V: {okV}' + (f' ({float(ratioV - 1):.4e})' if ratioV is not None else ''))
        if a.reserve:
            if name == 'centered':
                def test(d):
                    Blo_d, _ = boxes(cert, low, Wmax, n, d)
                    return cw(total(cen.alo(Blo_d[Wmax], d), Wmax, n), v)[0]
            else:
                def test(d, name=name):
                    Blo_d, Bhi_d = boxes(cert, low, Wmax, n, d)
                    return cw(total(naive(Blo_d, Bhi_d, Wmax, n, name), Wmax, n), v)[0]
            r = reserve(test) if ok else Z
            print(f'RESERVE {name:8s}: {float(r):.3e} = {float(r) / wid:.3g} x the max width')
    b = 1 / xc
    fl = math.floor(b * 10 ** 9)
    print(f'BOUND mu >= 1/x_c = {b.numerator}/{b.denominator} = {float(b):.12f} >= {fl // 10**9}.{fl % 10**9:09d}')
    if not all(res.values()):
        prob.append('a final step fails')
    print('VERDICT ' + ('HOLDS' if not prob else 'PROBLEMS: ' + '; '.join(prob)))


if __name__ == '__main__':
    main()
