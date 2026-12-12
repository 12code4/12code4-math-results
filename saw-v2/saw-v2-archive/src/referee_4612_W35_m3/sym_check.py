#!/usr/bin/env python3
"""Cross-class identities of the bridge matrices of 4.6.12 (h = x + y), checked on a certificate (referee of the
4.6.12 W = 35 certificate, machine 3, 2026-11-28).  Written from scratch; imports only latsym.read_lat (this review).

Lattice facts read and checked from the .lat file (class = position mod N, vertices p + N Z^2):
  * tau(x, y) = (y, x) is an automorphism with h(tau v) = h(v);
  * sigma(x, y) = (c - x, c - y) (c = 3 for src/lattices/4-6-12.lat) is an automorphism with h(sigma v) = 2c - h(v);
    sigma' = sigma o tau likewise;
  * every class i outside Z = {i: no neighbour above} has exactly one neighbour above, u(i), at height step d(i).
Identities (proofs in notes/review-4612-W35-m3-2026-11-claude.md, finding 5):
  (T)  B_W^{ij} = B_W^{tau i, tau j}                                      for all i, j, W;
  (R)  B_W^{ij} = B_W^{i', s(u(i))}  for s in {sigma, sigma'}, i with d(i) = 1, and every i' with d(i') = 1 and
       u(i') = s(j)                                                         (all W >= 1).
For every pair of keys (i, W, j) ~ (i', W, j') given by (T) or (R) the script checks, exactly (Fractions):
  * CERT/CERT: the two brackets [Plo, Phi + chi theta/(1-theta)] intersect; prints the largest relative midpoint gap;
  * LOW/LOW (top span, lower ends only): prints the largest relative gap |lo/lo' - 1|;
  * presence: a key and its partner are both present or both absent (an absent key is read as B = 0).
Usage: python3 sym_check.py LATFILE CERT [CERT ...]"""
import sys
from fractions import Fraction as F

from latsym import read_lat


def load(fn):
    cert, low, xc = {}, {}, None
    for line in open(fn):
        t = line.split()
        if not t:
            continue
        if t[0] == 'XC':
            xc = t[1]
        elif t[0] == 'CERT':
            Plo, Phi, chi, th = (F(float.fromhex(z)) for z in t[4:8])
            cert[(int(t[1]), int(t[2]), int(t[3]))] = (Plo, Phi + chi * th / (1 - th))
        elif t[0] == 'LOW':
            low[(int(t[1]), int(t[2]), int(t[3]))] = F(float.fromhex(t[4]))
    return xc, cert, low


def lattice_maps(fn, HA=1, HB=1):
    N, cls = read_lat(fn)
    pos = {p: c for c, (p, _) in enumerate(cls)}

    def image(A, b):
        perm = {}
        for ci, (p, nb) in enumerate(cls):
            q = ((A[0] * p[0] + A[1] * p[1] + b[0]) % N, (A[2] * p[0] + A[3] * p[1] + b[1]) % N)
            if q not in pos:
                return None
            img = sorted((A[0] * e[0] + A[1] * e[1], A[2] * e[0] + A[3] * e[1]) for e in nb)
            if img != sorted(cls[pos[q]][1]):
                return None
            perm[ci] = pos[q]
        return perm
    tau = image((0, 1, 1, 0), (0, 0))
    sig = image((-1, 0, 0, -1), (3, 3))
    sig2 = image((0, -1, -1, 0), (3, 3))
    assert tau and sig and sig2, 'expected automorphisms not found'
    up, d = {}, {}
    for c, (p, nb) in enumerate(cls):
        ups = [e for e in nb if HA * e[0] + HB * e[1] > 0]
        if not ups:
            continue
        assert len(ups) == 1, ('class with two neighbours above', c)
        e = ups[0]
        up[c] = pos[((p[0] + e[0]) % N, (p[1] + e[1]) % N)]
        d[c] = HA * e[0] + HB * e[1]
    return len(cls), tau, sig, sig2, up, d


def pairs(C, tau, sig, sig2, up, d):
    """(i, j) -> list of (i', j', rule) with B^{ij} = B^{i'j'} for every W."""
    out = {}
    for i in range(C):
        for j in range(C):
            L = [(tau[i], tau[j], 'T')]
            if d.get(i) == 1:
                for name, s in (('R', sig), ("R'", sig2)):
                    for i2 in range(C):
                        if d.get(i2) == 1 and up[i2] == s[j]:
                            L.append((i2, s[up[i]], name))
            out[(i, j)] = L
    return out


def main():
    lat, files = sys.argv[1], sys.argv[2:]
    C, tau, sig, sig2, up, d = lattice_maps(lat)
    print(f'# {lat}: tau = {tau}')
    print(f'# sigma = {sig}; sigma\' = {sig2}')
    print(f'# up-neighbour u(i) (height step d(i)): ' + ', '.join(f'{i}->{up[i]} (+{d[i]})' for i in sorted(up)))
    P = pairs(C, tau, sig, sig2, up, d)
    nR = sum(1 for L in P.values() for z in L if z[2] != 'T')
    print(f'# identity rules: {C * C} (T) pairs, {nR} (R)/(R\') pairs of (i, j)')
    allok = True
    for fn in files:
        xc, cert, low = load(fn)
        Wmax = max(k[1] for k in list(cert) + list(low))
        stats = {}
        bad = []
        for W in range(1, Wmax + 1):
            for (i, j), L in P.items():
                for (i2, j2, rule) in L:
                    k1, k2 = (i, W, j), (i2, W, j2)
                    if k1 >= k2:
                        continue
                    s = stats.setdefault(rule, {'cert': 0, 'low': 0, 'gap_cert': 0.0, 'gap_low': 0.0, 'absent': 0,
                                                'cert_top_W': 0, 'gap_cert_31': 0.0})
                    tbl = cert if W < Wmax else low
                    a, b = tbl.get(k1), tbl.get(k2)
                    if (a is None) != (b is None):
                        bad.append(('presence', rule, k1, k2))
                        continue
                    if a is None:
                        s['absent'] += 1
                        continue
                    if W < Wmax:
                        s['cert'] += 1
                        if not (a[0] <= b[1] and b[0] <= a[1]):
                            bad.append(('disjoint brackets', rule, k1, k2, float(a[0]), float(a[1]), float(b[0]), float(b[1])))
                        m1, m2 = (a[0] + a[1]) / 2, (b[0] + b[1]) / 2
                        g = abs(float(m1 / m2 - 1)) if m2 else 0.0
                        s['gap_cert'] = max(s['gap_cert'], g)
                        if W >= 31:
                            s['gap_cert_31'] = max(s['gap_cert_31'], g)
                    else:
                        s['low'] += 1
                        g = abs(float(a / b - 1))
                        s['gap_low'] = max(s['gap_low'], g)
        print(f'== {fn} (XC {xc}, Wmax {Wmax})')
        for rule, s in sorted(stats.items()):
            print(f'  ({rule}) {s["cert"]} CERT pairs, brackets intersect in all; max rel. midpoint gap {s["gap_cert"]:.2e} '
                  f'(W >= 31: {s["gap_cert_31"]:.2e}); {s["low"]} top LOW pairs, max |lo/lo\' - 1| = {s["gap_low"]:.2e}; '
                  f'{s["absent"]} pairs absent on both sides')
        for b in bad:
            print('  FAIL', b)
        print(f'  >>> {"ALL IDENTITY CHECKS PASS" if not bad else "FAILURES: %d" % len(bad)}')
        allok &= not bad
    sys.exit(0 if allok else 1)


if __name__ == '__main__':
    main()
