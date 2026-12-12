"""Referee (second pass): independent check of Lemma C3' : at every M in [n^2, R0^2-1] and every admissible d
where Q_d fails, check Q'_d exactly (Fractions). R0 from ref_qd.partA_ok (case bounds with domain checks).
Usage: python3 ref_qprime.py nlo nhi"""
import sys
from math import gcd
from fractions import Fraction as F
import ref_qd as Q

def admissible(n, M):
    out = []; d = M//n + 1
    while d**3 <= M*M:
        p = Q.SPF[d]
        if p != d:
            u = d//p; q = M//d
            if p <= u <= n-1 and u <= q: out.append((d, u, q))
        d += 1
    return out

def qd_ok(n, M, d, u, q, sigma):
    g = Q.gamma(d, M); num = g*sigma + d + g; den = d*sigma
    return num < den and num*(n-q+u-1) <= (u-1)*den

def qprime(n, M, d, u, q, adm):
    items = []
    for e, ue, qe in adm:
        if e == d or e % d == 0 or d % e == 0: continue
        L = d*e//gcd(d, e); c = -(-M//L)
        items.append((F(c, qe), qe-ue+1))
    items.sort(reverse=True)
    def W(k):
        s = F(0)
        for w, cap in items:
            if k <= 0: break
            t = min(cap, k); s += w*t; k -= t
        return s
    worst = None
    for m in range(1, min(q-u+1, n)+1):
        sl = q - (m + W(n-m))
        if worst is None or sl < worst: worst = sl
    return worst

if __name__ == '__main__':
    nlo, nhi = int(sys.argv[1]), int(sys.argv[2]); total = 0; gfail = 0; gmin = None
    for n in range(nlo, nhi+1):
        R = n
        while not Q.partA_ok(n, R)[0]: R += 1
        nf = 0; nqf = 0; mn = None
        for M in range(n*n, R*R):
            sigma = Q.ceil_sqrt(M//n + 1); adm = admissible(n, M)
            for d, u, q in adm:
                if qd_ok(n, M, d, u, q, sigma): continue
                nf += 1; s = qprime(n, M, d, u, q, adm)
                if s <= 0: nqf += 1
                if mn is None or s < mn[0]: mn = (s, M, d)
        total += nf; gfail += nqf
        if mn and (gmin is None or mn[0] < gmin[0]): gmin = (mn[0], n) + mn[1:]
        print('n=%d R0=%d Q_d fails=%d Qprime fails=%d least Qprime slack=%s' % (n, R, nf, nqf, None if mn is None else '%s (M=%d,d=%d)' % (float(mn[0]), mn[1], mn[2])))
    print('TOTAL Q_d failures', total, 'Qprime failures', gfail, 'least slack', gmin and (float(gmin[0]), gmin[1:]))
