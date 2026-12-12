#!/usr/bin/env python3
"""Completeness of a bridges_per certificate from the lattice alone (referee of 4.6.12 W = 35, machine 3, 2026-11-28).
Written from scratch; imports only latsym.read_lat (this review).

A Kesten bridge of span W from a class-i vertex v (height h0) ending in class j is a SAW w_0 = v, h0 < h(w_k) <= h0+W
(k >= 1), h(w_n) = h0 + W, class(w_n) = j.  B_W^{ij} != 0 iff such a SAW exists iff, in the graph induced on
{v} u {h0 < h <= h0 + W}, some class-j vertex at height h0 + W is reachable from v (loop-erase a walk: the result is a
SAW inside the same set with the same ends; v is only the start, as it has no neighbour inside the set except above).
The set is invariant under the height-preserving translations t0 Z (t0 = (N, -N) for h = x + y), so reachability can
be decided by BFS on the finite quotient (a quotient path lifts to a walk).  Keys (i, W, j):
  * every reachable key with W < Wmax must carry a CERT line (a missing key is read as B = 0 and B^hi enters A^lo
    with a minus sign), every reachable top key should carry a LOW line (a missing one only weakens the bound);
  * no line may sit on an unreachable key;
  * also reports the start classes with no reachable key (structurally zero rows, --zero-starts) and why.
Usage: python3 comp_check.py LATFILE HA HB CERT [START files ...]   (with START files: also checks that the CERT/LOW/XC
lines of CERT equal the union of those of the start files)"""
import sys
from collections import deque

from latsym import read_lat


def main():
    lat, HA, HB, certf, starts = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5:]
    N, cls = read_lat(lat)
    assert (HA, HB) == (1, 1), 'quotient by t0 = (N, -N) written for h = x + y'
    pos = {p: c for c, (p, _) in enumerate(cls)}
    C = len(cls)

    def canon(x, y):           # representative modulo t0 = (N, -N): x in [0, N)
        k = x // N
        return (x - k * N, y + k * N)

    def cl(x, y):
        return pos[(x % N, y % N)]

    def nbrs(x, y):
        c = cl(x, y)
        return [(x + dx, y + dy) for (dx, dy) in cls[c][1]]

    keys = {}
    for line in open(certf):
        t = line.split()
        if t and t[0] in ('CERT', 'LOW'):
            keys[(int(t[1]), int(t[2]), int(t[3]))] = t[0]
    Wmax = max(k[1] for k in keys)
    reach = set()
    zero_starts = []
    for i in range(C):
        px, py = cls[i][0]
        h0 = HA * px + HB * py
        any_i = False
        for W in range(1, Wmax + 1):
            start = (px, py)
            seen = {canon(*start)}
            dq = deque([start])
            ends = set()
            while dq:
                v = dq.popleft()
                for w in nbrs(*v):
                    hw = HA * w[0] + HB * w[1]
                    if not (h0 < hw <= h0 + W):
                        continue
                    cw = canon(*w)
                    if cw in seen:
                        continue
                    seen.add(cw)
                    dq.append(w)
                    if hw == h0 + W:
                        ends.add(cl(*w))
            for j in ends:
                reach.add((i, W, j))
                any_i = True
        if not any_i:
            ups = [d for d in cls[i][1] if HA * d[0] + HB * d[1] > 0]
            zero_starts.append((i, len(ups)))
    missing_cert = sorted(k for k in reach if k[1] < Wmax and keys.get(k) != 'CERT')
    missing_low = sorted(k for k in reach if k[1] == Wmax and keys.get(k) != 'LOW')
    spurious = sorted(k for k in keys if k not in reach)
    wrongkind = sorted(k for k in keys if (k[1] < Wmax) != (keys[k] == 'CERT'))
    print(f'# {lat} h = {HA}x + {HB}y, certificate {certf}: Wmax = {Wmax}, {len(keys)} lines')
    print(f'# reachable keys: {sum(1 for k in reach if k[1] < Wmax)} with W < Wmax, {sum(1 for k in reach if k[1] == Wmax)} at Wmax')
    print(f'# start classes with no bridge at any W <= Wmax: {[z[0] for z in zero_starts]} '
          f'(neighbours above: {[z[1] for z in zero_starts]})')
    hmod = {c: (HA * cls[c][0][0] + HB * cls[c][0][1]) % N for c in range(C)}
    cong = all((hmod[j] - hmod[i] - W) % N == 0 for (i, W, j) in reach)
    full = sum(1 for i in range(C) if i not in [z[0] for z in zero_starts] for W in range(1, Wmax + 1)
               for j in range(C) if (hmod[j] - hmod[i] - W) % N == 0)
    print(f'# every reachable key satisfies h_j = h_i + W (mod {N}): {cong}; congruence-allowed keys from the other '
          f'classes: {full}, reachable: {len(reach)} (so {full - len(reach)} allowed keys are unreachable)')
    print(f'missing CERT (W < Wmax): {missing_cert}')
    print(f'missing LOW (W = Wmax): {missing_low}')
    print(f'lines on unreachable keys: {spurious}')
    print(f'lines of the wrong kind: {wrongkind}')
    ok = not (missing_cert or missing_low or spurious or wrongkind)
    if starts:
        u = {}
        xcs = set()
        for f in starts:
            for line in open(f):
                t = line.split()
                if t and t[0] in ('CERT', 'LOW'):
                    k = (t[0],) + tuple(t[1:4])
                    if k in u:
                        print('duplicate key across start files', k); ok = False
                    u[k] = line.strip()
                elif t and t[0] == 'XC':
                    xcs.add(line.strip())
        c = {}
        cx = set()
        for line in open(certf):
            t = line.split()
            if t and t[0] in ('CERT', 'LOW'):
                c[(t[0],) + tuple(t[1:4])] = line.strip()
            elif t and t[0] == 'XC':
                cx.add(line.strip())
        same = (u == c) and (xcs == cx) and len(cx) == 1
        print(f'union of {len(starts)} start files == certificate lines (CERT, LOW, XC, byte for byte): {same}')
        ok &= same
    print('>>> COMPLETE' if ok else '>>> INCOMPLETE OR INCONSISTENT')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
