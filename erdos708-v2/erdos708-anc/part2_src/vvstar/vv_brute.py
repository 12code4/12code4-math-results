# vvstar: exact brute force for the V-V ratio of antichains (note: notes/vvstar-claude-2026-12-04.md, section 2).
#   R(V) = sum_{v != w in V, ordered} 1/lcm(v, w)  /  sum_{v in V} 1/v
# over all antichains V (no element divides another) of q distinct integers in [1, N].
# Exact integer arithmetic: with L = lcm(V), R = num/den, num = sum_ordered L/lcm(v,w), den = sum L/v.
# R is invariant under scaling, so only primitive V (gcd 1) are enumerated; every antichain is a multiple of a
# primitive one with the same R and a smaller maximum, so the maximum over all antichains in [1, N] is the same.
# Prints the maximum with its first witness, and the 12 largest distinct values with one primitive witness each.
# usage: vv_brute.py q N
import sys, time
from math import gcd
from fractions import Fraction as F

def lcm(a, b): return a // gcd(a, b) * b

def run(q, N):
    t0 = time.time(); best = {}  # value -> first witness
    cnt = 0
    if q == 3:
        for a in range(2, N + 1):
            for b in range(a + 1, N + 1):
                if b % a == 0: continue
                lab = lcm(a, b); gab = gcd(a, b)
                for c in range(b + 1, N + 1):
                    if c % a == 0 or c % b == 0 or gcd(gab, c) != 1: continue
                    lac = lcm(a, c); lbc = lcm(b, c); L = lcm(lab, c)
                    num = 2 * (L // lab + L // lac + L // lbc); den = L // a + L // b + L // c
                    cnt += 1
                    r = F(num, den)
                    if r not in best: best[r] = (a, b, c)
                # keep the dict small: retain only the 40 largest values
                if len(best) > 4000:
                    for k in sorted(best)[:-40]: del best[k]
    elif q == 4:
        for a in range(2, N + 1):
            for b in range(a + 1, N + 1):
                if b % a == 0: continue
                lab = lcm(a, b); gab = gcd(a, b)
                for c in range(b + 1, N + 1):
                    if c % a == 0 or c % b == 0: continue
                    lac = lcm(a, c); lbc = lcm(b, c); labc = lcm(lab, c); gabc = gcd(gab, c)
                    for d in range(c + 1, N + 1):
                        if d % a == 0 or d % b == 0 or d % c == 0 or gcd(gabc, d) != 1: continue
                        lad = lcm(a, d); lbd = lcm(b, d); lcd = lcm(c, d); L = lcm(labc, d)
                        num = 2 * (L // lab + L // lac + L // lbc + L // lad + L // lbd + L // lcd)
                        den = L // a + L // b + L // c + L // d
                        cnt += 1
                        r = F(num, den)
                        if r not in best: best[r] = (a, b, c, d)
                if len(best) > 4000:
                    for k in sorted(best)[:-40]: del best[k]
    else:
        raise SystemExit('q must be 3 or 4')
    top = sorted(best, reverse=True)
    mx = top[0]
    print('q=%d N=%d: %d primitive antichains; max R = %s = %.6f at %s; %.0f s' % (q, N, cnt, mx, float(mx), best[mx], time.time() - t0))
    print('  12 largest distinct values (first primitive witness in lexicographic order):')
    for r in top[:12]: print('    %-8s %.6f  %s' % (r, float(r), best[r]))
    return mx

if __name__ == '__main__':
    run(int(sys.argv[1]), int(sys.argv[2]))
