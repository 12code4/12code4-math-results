"""Fable referee: exact rational re-verification of a bridges_per certificate file.

Input: a file with lines  XC hex  /  CERT i W j Plo Phi chi theta  /  LOW i W j Plo  /  V c num/den.
Re-derived here (not copied from bridges_per_post.py):
  B_W^{ij} in [Plo, Phi + chi*theta/(1-theta)]  (W < Wmax),   B_Wmax^{ij} >= Plo;
  A_W = B_W - sum_{0<W'<W} A_{W'} B_{W-W'}  as interval matrices:
      A^lo_W = B^lo_W - sum A^hi_{W'} B^hi_{W-W'},   A^hi_W = B^hi_W - sum max(A^lo_{W'},0) B^lo_{W-W'};
  At = sum_W max(A^lo_W, 0);   check At v >= v for the file's v (>= 0, != 0)  =>  rho(At) >= 1.
Also: an own certificate vector (float Perron vector rounded to 2^-60), the exact 1/x_c, the printed
9-digit floor, and a robustness bisection: the largest uniform relative perturbation delta of every
B endpoint (lo*(1-delta), hi*(1+delta)) under which a certificate still exists.
Usage: python cert_fable.py CERTFILE [CERTFILE ...]
"""
import math
import sys
from fractions import Fraction


def hexf(s):
    return Fraction(float.fromhex(s))


def parse(fn):
    rec = {'cert': {}, 'low': {}, 'v': {}, 'xc': None, 'xc_hex': None, 'result': None, 'header': None}
    for line in open(fn, encoding='utf-8', errors='replace'):
        t = line.split()
        if not t:
            continue
        if t[0] == 'XC':
            assert rec['xc'] is None, 'two XC lines'
            rec['xc'], rec['xc_hex'] = hexf(t[1]), t[1]
        elif t[0] == 'CERT':
            key = (int(t[1]), int(t[2]), int(t[3]))
            assert key not in rec['cert'], ('duplicate CERT', key)
            rec['cert'][key] = tuple(hexf(z) for z in t[4:8])
        elif t[0] == 'LOW':
            key = (int(t[1]), int(t[2]), int(t[3]))
            assert key not in rec['low'], ('duplicate LOW', key)
            rec['low'][key] = hexf(t[4])
        elif t[0] == 'V':
            rec['v'][int(t[1])] = Fraction(t[2])
        elif line.startswith('# result:'):
            rec['result'] = line.strip()
        elif line.startswith('# bridges_per:'):
            rec['header'] = line.strip()
    return rec


def brackets(rec, delta=Fraction(0)):
    """B^lo, B^hi dictionaries (W < Wmax two-sided, W = Wmax lower only), Wmax, classes."""
    Wmax = max(W for (_, W, _) in list(rec['cert']) + list(rec['low']))
    assert {W for (_, W, _) in rec['low']} == {Wmax}, 'LOW lines must be exactly the top span'
    assert all(W < Wmax for (_, W, _) in rec['cert']), 'CERT line at the top span'
    Blo, Bhi = {}, {}
    for key, (Plo, Phi, chi, th) in rec['cert'].items():
        assert 0 <= th < 1 and 0 <= Plo <= Phi and chi >= 0, ('bad CERT', key)
        Blo[key] = Plo * (1 - delta)
        Bhi[key] = (Phi + chi * th / (1 - th)) * (1 + delta)
    for key, Plo in rec['low'].items():
        assert Plo >= 0
        Blo[key] = Plo * (1 - delta)
    cls = sorted({i for (i, _, _) in Blo} | {j for (_, _, j) in Blo})
    return Blo, Bhi, Wmax, cls


def renewal(Blo, Bhi, Wmax, cls):
    Z = Fraction(0)
    Alo, Ahi = {}, {}
    for W in range(1, Wmax + 1):
        for i in cls:
            for j in cls:
                lo = Blo.get((i, W, j), Z)
                hi = Bhi.get((i, W, j), Z) if W < Wmax else None
                for W1 in range(1, W):
                    W2 = W - W1
                    for k in cls:
                        lo -= Ahi[(i, W1, k)] * Bhi.get((k, W2, j), Z)
                        if hi is not None:
                            hi -= max(Alo[(i, W1, k)], Z) * Blo.get((k, W2, j), Z)
                Alo[(i, W, j)] = lo
                if hi is not None:
                    Ahi[(i, W, j)] = hi
    n = len(cls)
    At = [[sum(max(Alo[(cls[a], W, cls[b])], Z) for W in range(1, Wmax + 1)) for b in range(n)] for a in range(n)]
    return At, Alo, Ahi


def perron_float(M, iters=3000):
    n = len(M)
    v = [1.0] * n
    for _ in range(iters):
        w = [v[a] + sum(M[a][b] * v[b] for b in range(n)) for a in range(n)]
        s = sum(w)
        v = [z / s for z in w]
    lam = max(sum(M[a][b] * v[b] for b in range(n)) / v[a] for a in range(n) if v[a] > 0)
    lam_min = min(sum(M[a][b] * v[b] for b in range(n)) / v[a] for a in range(n) if v[a] > 0)
    return lam, lam_min, v


def own_vector(At):
    _, _, vf = perron_float([[float(z) for z in row] for row in At])
    return [Fraction(round(z * 2 ** 60), 2 ** 60) for z in vf]


def check_vector(At, v):
    n = len(At)
    if not (all(z >= 0 for z in v) and any(z > 0 for z in v)):
        return False, None
    Av = [sum(At[a][b] * v[b] for b in range(n)) for a in range(n)]
    ok = all(Av[a] >= v[a] for a in range(n))
    ratio = min(Av[a] / v[a] for a in range(n) if v[a] > 0)
    return ok, ratio


def certifies(rec, delta):
    Blo, Bhi, Wmax, cls = brackets(rec, delta)
    At, _, _ = renewal(Blo, Bhi, Wmax, cls)
    ok, _ = check_vector(At, own_vector(At))
    return ok


def main():
    allok = True
    for fn in sys.argv[1:]:
        rec = parse(fn)
        print(f'== {fn}')
        print(f'   {rec["header"]}')
        x = rec['xc']
        Blo, Bhi, Wmax, cls = brackets(rec)
        At, Alo, Ahi = renewal(Blo, Bhi, Wmax, cls)
        n = len(cls)
        v = [rec['v'].get(c, Fraction(0)) for c in cls]
        if not rec['v']:
            print('   (no V lines in the file: using my own certificate vector as the primary one)')
            v = own_vector(At)
        ok, ratio = check_vector(At, v)
        lam, lam_min, _ = perron_float([[float(z) for z in row] for row in At])
        vo = own_vector(At)
        ok2, ratio2 = check_vector(At, vo)
        inv = 1 / x
        fl9 = math.floor(inv * 10 ** 9) / 10 ** 9
        widths = max(((Bhi[k] - Blo[k]) / Bhi[k] for k in Bhi if Bhi[k] > 0), default=Fraction(0))
        maxth = max((th for (_, _, _, th) in rec['cert'].values()), default=Fraction(0))
        negA = sum(1 for z in Alo.values() if z < 0)
        print(f'   x_c = {rec["xc_hex"]} = {x.numerator}/{x.denominator};  1/x_c = {inv.numerator}/{inv.denominator} = {float(inv)!r};  floor9 = {fl9:.9f}')
        print(f'   Wmax = {Wmax}, classes {cls}, {len(rec["cert"])} CERT + {len(rec["low"])} LOW lines, max theta = {float(maxth):.6f}, '
              f'max relative B width = {float(widths):.3e}, A^lo entries < 0: {negA}')
        print(f'   float rho(At^lo) ~ {lam:.15f} (Collatz-Wielandt min ratio {lam_min:.15f})')
        print(f'   file vector v: nonneg & nonzero = {all(z >= 0 for z in v) and any(z > 0 for z in v)};  At v >= v exactly: {ok};  min_a (At v)_a / v_a = {float(ratio) if ratio is not None else None!r}')
        print(f'   own vector (2^-60 rounding of my Perron vector): At v >= v: {ok2}; min ratio {float(ratio2) if ratio2 is not None else None!r}')
        # claimed line
        claimed = None
        if rec['result']:
            claimed = rec['result'].split('mu >=')[-1].strip()
        print(f'   file says: {rec["result"]}  ->  consistent with floor9: {claimed == f"{fl9:.9f}" if claimed else "n/a"}')
        # robustness
        if ok:
            lo_d, hi_d = Fraction(0), Fraction(1, 10 ** 6)
            while not certifies(rec, hi_d) and hi_d > Fraction(1, 10 ** 18):
                hi_d /= 10
            if certifies(rec, hi_d):
                lo_d = hi_d; hi_d *= 10
                while certifies(rec, hi_d):
                    lo_d = hi_d; hi_d *= 10
                for _ in range(20):
                    mid = (lo_d + hi_d) / 2
                    if certifies(rec, mid):
                        lo_d = mid
                    else:
                        hi_d = mid
            print(f'   robustness: certificate survives a uniform extra relative error of {float(lo_d):.3e} on every B endpoint '
                  f'(the brackets are {float(widths):.1e} wide, so the margin is ~{float(lo_d / widths) if widths else float("inf"):.0f}x the widths)')
        verdict = 'CERTIFICATE HOLDS' if ok else 'CERTIFICATE FAILS'
        print(f'   >>> {verdict}: mu >= 1/x_c = {float(inv)!r} >= {fl9:.9f}')
        allok &= ok
    sys.exit(0 if allok else 1)


if __name__ == '__main__':
    main()
