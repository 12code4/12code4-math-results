"""Compare bridge series from three routes, and test rigorous containment of bper6 brackets
(referee of the bper6 phase-2 certificates, 2026-11-27).

  series  BR_FILES... -- SER_OR_LSER_FILES...
      BR lines (brute.c, independent), SER lines (bper --series, tm_build) and LSER lines (lean_harness, lean
      tables) are read; every key (i, W, j) that is nonzero in any route must be present in all, with equal
      coefficients up to the common length.  Keys are compared per route.
  contain XHEX DEG CERT_OUT BR_FILES...
      For each CERT i W j Plo Phi chi theta line of CERT_OUT (a bper --cert output at x = XHEX) and each LOW line:
      the true value B lies in [S_N, S_N + T], S_N = sum_{n<=N} b_n x^n (brute force, exact), and
      T = c_N x^N (d-1)x / (1 - (d-1)x), c_N = number of strip SAWs of length N (every longer bridge extends one of
      them by steps with <= d-1 choices each).  Checks, exactly in Fractions:
        CERT: Plo <= S_N + T and Phi + chi*theta/(1-theta) >= S_N  (the two intervals meet);
        LOW:  Plo <= S_N + T.
      Also counts the keys where the brute interval is narrower than the CERT bracket ("teeth"), and checks that
      every brute-force positive key has a line and vice versa.
"""
import sys
from fractions import Fraction as F


def read_series(files, tag):
    out = {}
    for fn in files:
        for line in open(fn):
            t = line.split()
            if t and t[0] == tag:
                out[(int(t[1]), int(t[2]), int(t[3]))] = [int(z) for z in t[4:]]
    return out


def series(args):
    k = args.index('--')
    br = read_series(args[:k], 'BR')
    other = {}
    for tag in ('SER', 'LSER'):
        s = read_series(args[k + 1:], tag)
        if s:
            other[tag] = s
    bad = 0
    for tag, s in other.items():
        keys = set(br) | set(s)
        nk = 0
        for key in sorted(keys):
            a, b = br.get(key), s.get(key)
            if a is None or b is None:
                # a key missing in one route is a mismatch unless the other route's coefficients are all 0
                z = a if a is not None else b
                if any(z):
                    print(f'MISMATCH {tag} {key}: present only in {"BR" if a is not None else tag}')
                    bad += 1
                continue
            L = min(len(a), len(b))
            if a[:L] != b[:L]:
                print(f'MISMATCH {tag} {key}: BR {a[:L]} vs {b[:L]}')
                bad += 1
            nk += 1
        print(f'# BR vs {tag}: {nk} common keys, coefficients compared up to the common length')
    print(f'SERIES {"OK" if bad == 0 else "FAIL"} mismatches={bad}')
    return 1 if bad else 0


def contain(args):
    x = F(float.fromhex(args[0]))
    d = int(args[1])
    cert, low = {}, {}
    for line in open(args[2]):
        t = line.split()
        if t and t[0] == 'CERT':
            cert[(int(t[1]), int(t[2]), int(t[3]))] = tuple(F(float.fromhex(z)) for z in t[4:8])
        elif t and t[0] == 'LOW':
            low[(int(t[1]), int(t[2]), int(t[3]))] = F(float.fromhex(t[4]))
    br, cN = {}, {}
    for fn in args[3:]:
        for line in open(fn):
            t = line.split()
            if t and t[0] == 'BR':
                br[(int(t[1]), int(t[2]), int(t[3]))] = [int(z) for z in t[4:]]
            elif t and t[0] == 'STRIPSAW':
                cN[(int(t[1]), int(t[2]))] = int(t[3])
    r = (d - 1) * x
    assert r < 1
    fail = teeth = 0
    Wc = max([W for (_, W, _) in cert] + [W for (_, W, _) in low])
    starts = {i for (i, _) in cN}
    for key in sorted(set(cert) | set(low) | {k for k in br if k[1] <= Wc and k[0] in starts}):
        i, W, j = key
        b = br.get(key, [])
        N = len(b) - 1 if b else None
        if (i, W) not in cN:
            print(f'NOBRUTE {key}')
            fail += 1
            continue
        if N is None:
            # brute found no bridge up to its NMAX; take N from any BR line of the same run
            N = next(len(v) - 1 for v in br.values())
            S = F(0)
        else:
            S = sum(F(c) * x ** n for n, c in enumerate(b))
        T = F(cN[(i, W)]) * x ** N * r / (1 - r)
        if key in cert:
            Plo, Phi, chi, th = cert[key]
            hi = Phi + chi * th / (1 - th)
            ok = Plo <= S + T and hi >= S
            if T < hi - Plo:
                teeth += 1
        elif key in low:
            ok = low[key] <= S + T
        else:
            ok = (S == 0)   # no line: the true value must be 0
        if not ok:
            print(f'FAIL {key}: S={float(S):.17g} T={float(T):.3g} line={cert.get(key, low.get(key))}')
            fail += 1
    print(f'CONTAIN {"OK" if fail == 0 else "FAIL"} keys={len(set(cert) | set(low))} failures={fail} teeth={teeth}')
    return 1 if fail else 0


if __name__ == '__main__':
    sys.exit(series(sys.argv[2:]) if sys.argv[1] == 'series' else contain(sys.argv[2:]))
