#!/usr/bin/env python3
"""A4: exact check, coefficient by coefficient, of the loop-erasure identity that Theorem 2
rests on (notes Sec. 1.2 / Thm 2 step 1):

  sum_{NRW omega, |omega| = n} 1  =  [z^n] sum_eta z^|eta| prod_{j<|eta|} F_j(eta; z) * F_|eta|(eta; z)

where F_j (j < |eta|) = generating polynomial of NRW loops at eta(j) whose interior avoids
eta[0, j) and whose penultimate vertex is != eta(j+1) (the OUTGOING step), and F_|eta| has no end
constraint.  LHS = 2d (2d-1)^(n-1).  Also evaluates the variant with the end constraint on the
INCOMING step (penultimate != eta(j-1)), which must fail, to show the test is sensitive.
Exact integer arithmetic, own enumeration.
Usage: python3 a4_identity.py d nmax
"""
import sys
from collections import defaultdict


def main(d, nmax):
    dirs = []
    for i in range(d):
        for s in (1, -1):
            v = [0] * d; v[i] = s; dirs.append(tuple(v))
    add = lambda a, b: tuple(x + y for x, y in zip(a, b))
    neg = lambda a: tuple(-x for x in a)

    def loops(start, taboo, maxlen):
        """counts[len][last_step] of NRW loops at start avoiding taboo (interior), len>=1."""
        res = [defaultdict(int) for _ in range(maxlen + 1)]
        cur = defaultdict(int)
        for c in dirs:
            p = add(start, c)
            if p not in taboo:
                cur[(p, c)] += 1
        for L in range(2, maxlen + 1):
            nxt = defaultdict(int)
            for (p, a), m in cur.items():
                for c in dirs:
                    if c == neg(a):
                        continue
                    q = add(p, c)
                    if q in taboo:
                        continue
                    nxt[(q, c)] += m
            cur = nxt
            for (p, a), m in cur.items():
                if p == start:
                    res[L][a] += m
        return res

    rhs_out = [0] * (nmax + 1)
    rhs_in = [0] * (nmax + 1)
    origin = tuple([0] * d)

    def polymul(a, b, deg):
        r = [0] * (deg + 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b[:deg + 1 - i]):
                    r[i + j] += x * y
        return r

    def rec(path):
        m = len(path) - 1
        budget = nmax - m
        if budget < 0:
            return
        # loop polynomials
        P_out = [1] + [0] * budget
        P_in = [1] + [0] * budget
        if budget >= 4:
            for j in range(m + 1):
                taboo = set(path[:j])
                lp = loops(path[j], taboo, budget)
                f_out = [1] + [0] * budget
                f_in = [1] + [0] * budget
                for L in range(1, budget + 1):
                    for a, cnt in lp[L].items():
                        pen = add(path[j], neg(a))
                        if j == m or pen != path[j + 1]:
                            f_out[L] += cnt
                        if j == m or j == 0 or pen != path[j - 1]:
                            f_in[L] += cnt
                P_out = polymul(P_out, f_out, budget)
                P_in = polymul(P_in, f_in, budget)
        for i in range(budget + 1):
            rhs_out[m + i] += P_out[i]
            rhs_in[m + i] += P_in[i]
        if m < nmax:
            used = set(path)
            for c in dirs:
                q = add(path[-1], c)
                if q not in used:
                    path.append(q); rec(path); path.pop()

    rec([origin])
    ok = True
    for n in range(nmax + 1):
        lhs = 1 if n == 0 else 2 * d * (2 * d - 1) ** (n - 1)
        print(f'd={d} n={n}: NRW count {lhs}  identity(outgoing end constraint) {rhs_out[n]}  '
              f'{"OK" if lhs == rhs_out[n] else "MISMATCH"}   [incoming-constraint variant {rhs_in[n]}]')
        ok &= lhs == rhs_out[n]
    print('IDENTITY OK' if ok else 'IDENTITY FAILS')


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]))
