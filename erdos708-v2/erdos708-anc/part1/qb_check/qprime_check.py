#!/usr/bin/env python3
"""Lemma C3' check (note Section 5b), own code, exact Fractions.
For each n and each M in [n^2, R0(n)^2 - 1] and each admissible d (as in c3_check.py) where Q_d fails, test Q'_d:
  E(d) = admissible e != d (same n, M) with d does not divide e and e does not divide d;
  w_e = ceil(M / lcm(d, e)) / q_e,  cap_e = q_e - u_e + 1;
  W_d(k) = max sum w_e m_e over real 0 <= m_e <= cap_e, sum m_e <= k   (fractional knapsack, greedy by w_e);
  Q'_d: m + W_d(n - m) < q_d for every integer 1 <= m <= min(q_d - u_d + 1, n).
  slack' := q_d - max_m (m + W_d(n - m)) (> 0 required).
Also (mode 'all') evaluates Q'_d at every admissible d, to report how often Q'_d alone would suffice.
Usage: python3 -I qprime_check.py NLO NHI [all]"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
from math import gcd
from c3_check import R0, admissible, slack


def W(items, k):
    """fractional knapsack: items = list of (w, cap) sorted by w descending; budget k >= 0."""
    tot = F(0)
    left = F(k)
    for w, cap in items:
        if left <= 0:
            break
        take = min(F(cap), left)
        tot += w * take
        left -= take
    return tot


def qprime(n, M, d, u, adm):
    q = M // d
    items = []
    for e, pe, ue in adm:
        if e == d or e % d == 0 or d % e == 0:
            continue
        L = d * e // gcd(d, e)
        w = F(-(-M // L), M // e)
        items.append((w, M // e - ue + 1))
    items.sort(key=lambda t: -t[0])
    worst = None
    for m in range(1, min(q - u + 1, n) + 1):
        v = m + W(items, n - m)
        if worst is None or v > worst[0]:
            worst = (v, m)
    return q - worst[0], worst[1]


if __name__ == '__main__':
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    allmode = len(sys.argv) > 3 and sys.argv[3] == 'all'
    grand_fail = grand_resc = 0
    gmin = None
    for n in range(lo, hi + 1):
        R, _ = R0(n)
        nfail = nresc = 0
        mn = None
        qp_only_fail = 0
        for M in range(n * n, R * R):
            adm = list(admissible(n, M))
            for d, p, u in adm:
                ok, s = slack(n, M, d, u)
                qd = ok and s >= 0
                if qd and not allmode:
                    continue
                sp, marg = qprime(n, M, d, u, adm)
                if not qd:
                    nfail += 1
                    if sp > 0:
                        nresc += 1
                    else:
                        print(f"  NOT RESCUED: n={n} M={M} d={d} slack'={sp} at m={marg}")
                    if mn is None or sp < mn[0]:
                        mn = (sp, M, d, marg)
                elif sp <= 0:
                    qp_only_fail += 1
        grand_fail += nfail; grand_resc += nresc
        line = (f"n={n} R0={R}: Q_d failures {nfail}, rescued by Q'_d {nresc}"
                + (f"; least Q' slack at failures {mn[0]} = {float(mn[0]):.4f} (M={mn[1]}, d={mn[2]}, worst m={mn[3]})" if mn else ""))
        if allmode:
            line += f"; admissible d where Q_d holds but Q'_d fails: {qp_only_fail}"
        print(line, flush=True)
        if mn and (gmin is None or mn[0] < gmin[0]):
            gmin = (mn[0], n) + mn[1:]
    print(f"TOTAL n={lo}..{hi}: Q_d failures {grand_fail}, rescued {grand_resc}; least slack' {gmin[0]} = {float(gmin[0]):.4f} at n={gmin[1]}, M={gmin[2]}, d={gmin[3]}, m={gmin[4]}" if gmin else "no failures")
