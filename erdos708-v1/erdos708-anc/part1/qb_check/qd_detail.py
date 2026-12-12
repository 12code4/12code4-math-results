#!/usr/bin/env python3
"""Per-n detail of the Q_d failures below M1(n): for each failing d, the range of M where it fails and the
least slack; and the failing d at M = n^2 and at M = M1-1.  Uses c3_check.py (own code)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c3_check import R0, admissible, slack
lo, hi = int(sys.argv[1]), int(sys.argv[2])
for n in range(lo, hi + 1):
    R, _ = R0(n)
    byd = {}
    for M in range(n * n, R * R):
        for d, p, u in admissible(n, M):
            ok, s = slack(n, M, d, u)
            if not ok or s < 0:
                e = byd.setdefault(d, [M, M, s, M, 0])
                e[1] = M; e[4] += 1
                if s < e[2]:
                    e[2], e[3] = s, M
    if not byd:
        print(f"n={n}: no failures"); continue
    M1 = max(e[1] for e in byd.values()) + 1
    parts = [f"d={d}(={d//min(q for q in range(2,d) if d%q==0)}*..) M in [{e[0]},{e[1]}] ({e[4]} M) min slack {e[2]} at M={e[3]}"
             for d, e in sorted(byd.items())]
    print(f"n={n} M1={M1}: " + "; ".join(parts))
