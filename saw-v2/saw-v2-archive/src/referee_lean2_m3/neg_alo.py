#!/usr/bin/env python3
"""Referee round 3 (machine 3, 2026-11-27): the entries of the naive renewal of cert_ref.py whose lower end A^lo is
negative (clipped to 0 in M), with their upper end A^hi, compared with the size of the M entry they sit in.  A^hi
small against M means the clipping costs nothing material; the cancellation there is what makes the naive reserve
small.  Usage: neg_alo.py CERTFILE"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cert_ref as cr
from fractions import Fraction
X, cert, low, V, hdr = cr.parse(sys.argv[1])
Wmax = max(W for (_, W, _) in list(cert) + list(low))
cls = sorted({k[0] for k in list(cert) + list(low)} | {k[2] for k in list(cert) + list(low)})
Blo, Bhi = {}, {}
for k, (Plo, Phi, chi, th) in cert.items():
    Blo[k] = Plo; Bhi[k] = Phi + chi * th / (1 - th)
for k, v in low.items():
    Blo[k] = v
Z = Fraction(0); Alo, Ahi = {}, {}
for W in range(1, Wmax + 1):
    for i in cls:
        for j in cls:
            lo = Blo.get((i, W, j), Z); hi = Bhi.get((i, W, j), Z) if W < Wmax else None
            for W1 in range(1, W):
                for k in cls:
                    lo -= Ahi.get((i, W1, k), Z) * Bhi.get((k, W - W1, j), Z)
                    if hi is not None:
                        hi -= max(Alo.get((i, W1, k), Z), Z) * Blo.get((k, W - W1, j), Z)
            Alo[(i, W, j)] = lo
            if hi is not None: Ahi[(i, W, j)] = hi
M = {(a, b): sum((max(Alo[(a, W, b)], Z) for W in range(1, Wmax + 1)), Z) for a in cls for b in cls}
for k, v in sorted(Alo.items()):
    if v < 0:
        i, W, j = k; ah = Ahi.get(k)
        print(f'A^lo{k} = {float(v):+.3e}  A^hi = {float(ah) if ah is not None else None:.3e}  B^lo = {float(Blo.get(k, Z)):.6e}  '
              f'M[{i},{j}] = {float(M[(i, j)]):.6e}  A^hi/M = {float(ah / M[(i, j)]) if ah is not None and M[(i, j)] else float("nan"):.2e}')
