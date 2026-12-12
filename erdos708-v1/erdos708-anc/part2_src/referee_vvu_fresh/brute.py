# Fresh referee (2026-12-05): brute force of Lemma VVu (and Lemma VVs) over every primitive 4-antichain with
# max <= N and spread t <= 15/2.  Exact integers.  Table = own table from u4gen.py (identical to the builder's).
# For each V: j = least grid index with s_j = 4 + j/200 >= t(V); test U(V) >= u4(s_j) D(V) and R(V) <= rho4(s_j).
# Also records, per grid point, min U/D over the sets with t <= s_j (sharpness of the table within max <= N).
# usage: brute.py N own_table out
import sys, time
from fractions import Fraction as F
from math import gcd

def lcm(a, b): return a // gcd(a, b) * b

def main(N, tab, outp):
    U4 = {}; R4 = {}
    for line in open(tab):
        if line.startswith('#'): continue
        f = line.split(); j = int((F(f[0]) - 4) * 200); R4[j] = F(f[1]); U4[j] = F(f[2])
    JM = max(U4)
    t0 = time.time(); cnt = 0; viol = []; violR = []; bestu = {}; worst = None
    for d in range(4, N + 1):
        lo = -(-2 * d // 9)                        # t <= 15/2 needs every v >= d/4.5
        cand = [v for v in range(max(lo, 2), d) if d % v]
        L = len(cand)
        for i in range(L):
            a = cand[i]
            for k in range(i + 1, L):
                b = cand[k]
                if b % a == 0: continue
                for m in range(k + 1, L):
                    c = cand[m]
                    if c % a == 0 or c % b == 0: continue
                    if gcd(gcd(gcd(a, b), c), d) != 1: continue
                    # t - 4 = (d(bc + ac + ab) - 3abc)/(abc)
                    num = d * (b * c + a * c + a * b) - 3 * a * b * c; den = a * b * c
                    if 2 * num > 7 * den: continue          # t > 15/2
                    j = -(-200 * num // den)
                    if j < 1: j = 1
                    cnt += 1
                    V = (a, b, c, d)
                    Lw = lcm(lcm(a, b), lcm(c, d))
                    l = {}
                    pairs = 0; Un = 0
                    # inclusion-exclusion
                    ab, ac, ad, bc, bd, cd = lcm(a, b), lcm(a, c), lcm(a, d), lcm(b, c), lcm(b, d), lcm(c, d)
                    abc, abd, acd, bcd = lcm(ab, c), lcm(ab, d), lcm(ac, d), lcm(bc, d)
                    Dn = Lw // a + Lw // b + Lw // c + Lw // d
                    Nn = Lw // ab + Lw // ac + Lw // ad + Lw // bc + Lw // bd + Lw // cd
                    Un = Dn - Nn + (Lw // abc + Lw // abd + Lw // acd + Lw // bcd) - 1
                    u = U4[j]; r = R4[j]
                    if Un * u.denominator < u.numerator * Dn: viol.append((V, F(Un, Dn), u))
                    if 2 * Nn * r.denominator > r.numerator * Dn: violR.append((V, F(2 * Nn, Dn), r))
                    q = F(Un, Dn)
                    if j not in bestu or q < bestu[j][0]: bestu[j] = (q, V)
                    rr = q / u
                    if worst is None or rr < worst[0]: worst = (rr, V, j)
    out = open(outp, 'w')
    print('# brute force VVu/VVs: primitive 4-antichains, max <= %d, t <= 15/2: %d sets, %.0f s' % (N, cnt, time.time() - t0), file=out)
    print('# VVu violations U < u4(s) D: %d %s' % (len(viol), viol[:5]), file=out)
    print('# VVs violations R > rho4(s): %d %s' % (len(violR), violR[:5]), file=out)
    print('# min (U/D)/u4 = %s at %s (grid j=%d)' % (float(worst[0]), worst[1], worst[2]), file=out)
    # prefix minimum over j: min U/D over sets with t <= s_j, compared with u4(s_j)
    cur = None; eq = 0; rows = []
    for j in range(1, JM + 1):
        if j in bestu and (cur is None or bestu[j][0] < cur[0]): cur = bestu[j]
        if cur is None: continue
        if cur[0] == U4[j]: eq += 1
        rows.append((j, cur, U4[j]))
    print('# grid points where min U/D (max <= N) equals u4 exactly: %d of %d' % (eq, len(rows)), file=out)
    print('# s  min_U/D(t<=s, max<=N)  witness  u4(s)  equal', file=out)
    for j, cur, u in rows:
        print(4 + F(j, 200), cur[0], ','.join(map(str, cur[1])), u, int(cur[0] == u), file=out)
    out.close()

if __name__ == '__main__':
    main(int(sys.argv[1]), sys.argv[2], sys.argv[3])
