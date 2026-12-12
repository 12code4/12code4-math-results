"""Fable referee: independent brute-force bridge counts on a periodic lattice, from the definitions only.

Bridge from v_i of span W: SAW w_0 = v_i with h(w_0) < h(w_t) <= h(w_n) = h(w_0) + W for 0 < t <= n.
Renewal point: 0 < k < n with h(w_t) <= h(w_k) (t <= k) and h(w_t) > h(w_k) (t > k).  Irreducible = none.
Counts b[i,W,j,n], a[i,W,j,n] (j = end class, n = length).  Checks the matrix renewal identity
  b_W^{ij}(n) = a_W^{ij}(n) + sum_{W'<W} sum_k sum_{m<n} a_{W'}^{ik}(m) b_{W-W'}^{kj}(n-m)
on the enumerated data and compares b with the SER lines of `bper --series` if given.

Usage: python brute_fable.py LAT A B [--off o,o,..] --wmax W --nmax N [--ser SERFILE]
"""
import argparse
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common_fable import Lattice, Height, parse_off  # noqa: E402


def irreducible(hs):
    """hs = heights w_0..w_n of a bridge; True iff no renewal point."""
    n = len(hs) - 1
    sufmin = [None] * (n + 1)
    m = hs[n]
    for t in range(n, -1, -1):
        m = min(m, hs[t])
        sufmin[t] = m
    pm = hs[0]
    for k in range(1, n):
        pm = max(pm, hs[k])
        if pm == hs[k] and sufmin[k + 1] > hs[k]:
            return False
    return True


def enumerate_bridges(lat, h, Wmax, nmax):
    b, a = Counter(), Counter()
    sys.setrecursionlimit(10000)
    for i in range(lat.C):
        v0 = lat.pos[i]
        h0 = h(v0)
        path, hs, occ = [v0], [h0], {v0}

        def rec(runmax):
            v, n = path[-1], len(path) - 1
            if n >= 1 and hs[-1] == runmax:
                key = (i, hs[-1] - h0, lat.clsof(v), n)
                b[key] += 1
                if irreducible(hs):
                    a[key] += 1
            if n == nmax:
                return
            for w in lat.nbrs(v):
                if w in occ:
                    continue
                hw = h(w)
                if hw <= h0 or hw > h0 + Wmax:
                    continue
                path.append(w); hs.append(hw); occ.add(w)
                rec(max(runmax, hw))
                path.pop(); hs.pop(); occ.discard(w)

        rec(h0)
    return b, a


def check_renewal(b, a, nmax):
    """Returns the number of cells violating the matrix renewal identity (all cells with n <= nmax)."""
    bad = 0
    a_by_i = {}
    for (i, W1, k, m), av in a.items():
        a_by_i.setdefault(i, []).append((W1, k, m, av))
    for (i, W, j, n), val in b.items():
        s = a.get((i, W, j, n), 0)
        for (W1, k, m, av) in a_by_i.get(i, []):
            if W1 < W and m < n:
                s += av * b.get((k, W - W1, j, n - m), 0)
        if s != val:
            bad += 1
            if bad <= 5:
                print('RENEWAL MISMATCH', (i, W, j, n), 'b =', val, 'rhs =', s)
    return bad


def read_ser(fn):
    ser = {}
    for line in open(fn):
        if line.startswith('SER '):
            t = line.split()
            i, W, j = int(t[1]), int(t[2]), int(t[3])
            for n, c in enumerate(t[4:]):
                ser[(i, W, j, n)] = int(c)
    return ser


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('lat'); ap.add_argument('a', type=int); ap.add_argument('b', type=int)
    ap.add_argument('--off', default=None)
    ap.add_argument('--wmax', type=int, required=True); ap.add_argument('--nmax', type=int, required=True)
    ap.add_argument('--ser', default=None)
    ap.add_argument('--dump', default=None, help='write b and a counts to this file')
    args = ap.parse_args()
    lat = Lattice(args.lat)
    h = Height(lat, args.a, args.b, parse_off(args.off, lat.C))
    b, a = enumerate_bridges(lat, h, args.wmax, args.nmax)
    bad = check_renewal(b, a, args.nmax)
    print(f'# brute_fable {os.path.basename(args.lat)} h=({args.a},{args.b}) off={h.off} Wmax={args.wmax} nmax={args.nmax}: '
          f'{len(b)} nonzero b cells, {len(a)} nonzero a cells, total bridges {sum(b.values())}, irreducible {sum(a.values())}; '
          f'renewal identity: {"ALL OK" if bad == 0 else f"{bad} MISMATCHES"}')
    if args.dump:
        with open(args.dump, 'w') as fh:
            for key in sorted(b):
                fh.write(f'B {key[0]} {key[1]} {key[2]} {key[3]} {b[key]} {a.get(key, 0)}\n')
    rc = 1 if bad else 0
    if args.ser:
        ser = read_ser(args.ser)
        keys = set(k for k in b if k[1] <= args.wmax and k[3] <= args.nmax) | set(k for k in ser if k[1] <= args.wmax and k[3] <= args.nmax and k[3] >= 1)
        mism = 0
        for k in sorted(keys):
            if b.get(k, 0) != ser.get(k, 0):
                mism += 1
                if mism <= 5:
                    print('SERIES MISMATCH', k, 'brute', b.get(k, 0), 'tm', ser.get(k, 0))
        print(f'# brute_fable vs TM series ({args.ser}): {len(keys)} nonzero cells compared, {"ALL OK" if mism == 0 else f"{mism} MISMATCHES"}')
        rc |= 1 if mism else 0
    sys.exit(rc)


if __name__ == '__main__':
    main()
