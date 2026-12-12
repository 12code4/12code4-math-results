"""Symmetry cross-check of certificate brackets (referee of the bper6 phase-2 certificates, 2026-11-27).

Derivation [proved]: let R in GL_2(Z) with R^2 = I map every class position p_c (mod N) to a class position
p_{s(c)} and the edge list of c onto that of s(c) (d -> R d), and preserve the height functional,
(HA, HB) R = (HA, HB), with offsets o_{s(c)} = o_c.  Then v -> R v is a graph automorphism with h(Rv) = h(v).
It maps the bridges of span W from v_i bijectively onto the bridges of span W from R v_i, a vertex of class s(i),
i.e. (translating) onto the bridges from v_{s(i)}, preserving length and sending end class j to s(j).  Hence
B_W^{s(i) s(j)}(x) = B_W^{ij}(x) exactly.

The certificates were computed without --sym: every start class has its own run (its own strip, sweep order and
state numbering; R reverses the sweep s = x - y on 3.4.6.4 and 3^4.6).  So for every pair of keys
(i, W, j) ~ (s(i), W, s(j)):
  - CERT brackets must intersect (both contain the same true value) -- a necessary condition for soundness;
  - their relative difference should be at the rounding scale (consistency of independently built tables);
  - LOW values (top span, lower bounds of the same number) should agree to the rounding scale.
Usage: python3 sym_check.py LATFILE CERTFILE
"""
import itertools
import sys
from fractions import Fraction as F


def read_lat(fn):
    tok = open(fn).read().split()
    N, C = int(tok[0]), int(tok[1])
    p, pos, nbr = 2, [], []
    for c in range(C):
        x, y, d = int(tok[p]), int(tok[p + 1]), int(tok[p + 2])
        p += 3
        nbr.append(sorted((int(tok[p + 2 * k]), int(tok[p + 2 * k + 1])) for k in range(d)))
        p += 2 * d
        pos.append((x, y))
    return N, C, pos, nbr


def symmetries(N, C, pos, nbr, HA, HB):
    cl = {pq: c for c, pq in enumerate(pos)}
    out = []
    for a, b, c, d in itertools.product((-1, 0, 1), repeat=4):
        if a * d - b * c not in (1, -1):
            continue
        R = ((a, b), (c, d))
        if (a * a + b * c, a * b + b * d, c * a + d * c, c * b + d * d) != (1, 0, 0, 1):
            continue
        if (HA * a + HB * c, HA * b + HB * d) != (HA, HB):
            continue
        if R == ((1, 0), (0, 1)):
            continue
        s, ok = [], True
        for k in range(C):
            x, y = pos[k]
            q = ((a * x + b * y) % N, (c * x + d * y) % N)
            if q not in cl:
                ok = False
                break
            k2 = cl[q]
            if sorted((a * dx + b * dy, c * dx + d * dy) for (dx, dy) in nbr[k]) != nbr[k2]:
                ok = False
                break
            s.append(k2)
        if ok:
            out.append((R, s))
    return out


def main():
    latfn, certfn = sys.argv[1], sys.argv[2]
    hdr = None
    cert, low = {}, {}
    for line in open(certfn):
        t = line.split()
        if line.startswith('# bridges_per:') and hdr is None:
            hdr = line
        elif t and t[0] == 'CERT':
            Plo, Phi, chi, th = (F(float.fromhex(z)) for z in t[4:8])
            cert[(int(t[1]), int(t[2]), int(t[3]))] = (Plo, Phi + chi * th / (1 - th))
        elif t and t[0] == 'LOW':
            low[(int(t[1]), int(t[2]), int(t[3]))] = F(float.fromhex(t[4]))
    hf = [z for z in hdr.split() if z.startswith('h=')][0][2:]
    off = [int(z) for z in [z for z in hdr.split() if z.startswith('off=')][0][4:].split(',')]
    HA, HB = (int(z) for z in hf.replace('y', '').split('x+'))
    N, C, pos, nbr = read_lat(latfn)
    syms = symmetries(N, C, pos, nbr, HA, HB)
    syms = [(R, s) for (R, s) in syms if all(off[s[c]] == off[c] for c in range(C))]
    print(f'# {certfn}: h = {HA}x+{HB}y, {len(syms)} nontrivial symmetries: {syms}')
    for R, s in syms:
        nonfix = [c for c in range(C) if s[c] != c]
        if not nonfix:
            print(f'# R={R}: fixes every class, no cross-class test')
            continue
        bad, npair, maxrel, maxrel_w, nlow, maxlow = 0, 0, 0.0, 0.0, 0, 0.0
        for (i, W, j), (lo, hi) in cert.items():
            k2 = (s[i], W, s[j])
            if k2 == (i, W, j) or s[i] == i:
                continue
            if k2 not in cert:
                print(f'MISSING image of CERT {(i, W, j)}: {k2}')
                bad += 1
                continue
            lo2, hi2 = cert[k2]
            npair += 1
            if max(lo, lo2) > min(hi, hi2):
                print(f'DISJOINT {(i, W, j)} [{float(lo)!r}, {float(hi)!r}] vs {k2} [{float(lo2)!r}, {float(hi2)!r}]')
                bad += 1
            if hi > 0:
                rel = abs(float((lo + hi - lo2 - hi2) / (hi + hi2)))
                w = float((hi - lo) / hi)
                maxrel = max(maxrel, rel)
                maxrel_w = max(maxrel_w, rel / w if w > 0 else 0)
        for (i, W, j), v in low.items():
            k2 = (s[i], W, s[j])
            if s[i] == i:
                continue
            if k2 not in low:
                print(f'MISSING image of LOW {(i, W, j)}: {k2}')
                bad += 1
                continue
            nlow += 1
            maxlow = max(maxlow, abs(float((v - low[k2]) / v)))
        print(f'SYM R={R} s={s}: {npair} CERT pairs between different start classes (all intersect: {bad == 0}); '
              f'max relative midpoint difference {maxrel:.2e} (= {maxrel_w:.2f} x the bracket width); '
              f'{nlow} LOW pairs, max relative difference {maxlow:.2e}')
        print('SYMCHECK ' + ('OK' if bad == 0 else 'FAIL'))


if __name__ == '__main__':
    main()
