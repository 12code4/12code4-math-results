"""Exact post-processing for tube_exact.c (a=6, B=6), third independent check, 2026-12-04.

Checks, all in exact integer arithmetic:
 (a) every candidate / sample line: V printed by C == float32 entry * 2^K (read independently with numpy);
 (b) sum_t y_t == sum_s V_s * deg(s), deg(s) = prod_i c(s_i | s_{i+1}) (number of O-states compatible with s;
     t_i must avoid s_i and s_{i+1}), c(m) = #independent masks of C_6 disjoint from m;
 (c) for every candidate and sample index s: w_s == sum_{s'} V_{s'} prod_i c(s_i|s'_i|s_{i+1}|s'_{i+1})
     (the (s,s') entry of M M^T counts t with each t_i avoiding s_i, s_{i+1}, s'_i, s'_{i+1});
 (d) R = max over candidates of w_s / V_s as an exact Fraction; 1.4377386434^72 >= R; R decimal and R^(1/72).
Usage: python3 -I verify_exact.py v66.bin cand66.txt
"""
import sys
from fractions import Fraction
import numpy as np

a, B = 6, 6
vfile, cfile = sys.argv[1], sys.argv[2]
ms = [m for m in range(64) if m & ((((m << 1) | (m >> 5)) & 63)) == 0]
n = len(ms)
assert n == 18
NS = n ** a
c = np.array([sum(1 for x in ms if x & m == 0) for m in range(64)], dtype=np.int64)
maskarr = np.array(ms, dtype=np.uint8)

hdr = open(cfile).readline()
K = int(hdr.split('K=')[1].split()[0])
sum_y = int(hdr.split('sum_y=')[1].split()[0])
cands, samples = [], []
for line in open(cfile):
    if line.startswith('#'):
        continue
    p = line.split()
    if p[0] == 'S':
        samples.append((int(p[1]), int(p[2]), int(p[3])))
    else:
        cands.append((int(p[0]), int(p[1]), int(p[2])))

v32 = np.fromfile(vfile, dtype='<f4')
assert v32.size == NS and np.all(v32 > 0) and np.all(np.isfinite(v32))
V = (v32.astype(np.float64) * 2.0 ** K)
assert np.all(V == np.floor(V)) and V.max() < 2 ** 53
V = V.astype(np.int64)
del v32
# (a)
for (i, Vi, wi) in cands + samples:
    assert int(V[i]) == Vi, ("V mismatch", i)
    assert Fraction(float(np.fromfile(vfile, dtype='<f4', count=1, offset=4 * i)[0])) * 2 ** K == Vi
print("(a) V values of", len(cands), "candidates and", len(samples), "samples match the float32 file exactly")

# digit-mask arrays md[i][s] = mask of line i of state s
idx = np.arange(NS, dtype=np.int64)
md = []
for i in range(a):
    md.append(maskarr[(idx // n ** i) % n])
del idx
Vparts = [(V >> (16 * j)) & 0xFFFF for j in range(3)]   # V < 2^48
assert int(V.max()) < 2 ** 48


def exact_dot(weights):
    """sum_s V_s * weights_s exactly (weights int64 < 2^26)."""
    tot = 0
    CH = 1 << 20
    for j in range(3):
        prod = Vparts[j] * weights          # < 2^16 * 2^26
        for st in range(0, NS, CH):
            tot += int(prod[st:st + CH].sum()) << (16 * j)   # chunk sum < 2^62
    return tot


def weight_for(extra):
    """prod_i c(md_i | md_{i+1} | extra_i), extra_i a scalar mask."""
    wgt = np.ones(NS, dtype=np.int64)
    for i in range(a):
        u = md[i] | md[(i + 1) % a] | np.uint8(extra[i])
        wgt *= c[u]
    return wgt


# (b)
sy = exact_dot(weight_for([0] * a))
assert sy == sum_y, (sy, sum_y)
print("(b) sum_t y_t =", sy, "== C value")

# (c)
def digits(s):
    return [ms[(s // n ** i) % n] for i in range(a)]

for (s, Vs, ws) in cands + samples:
    d = digits(s)
    extra = [d[i] | d[(i + 1) % a] for i in range(a)]
    w = exact_dot(weight_for(extra))
    assert w == ws, ("w mismatch", s, w, ws)
print("(c) w_s recomputed by the product formula for all", len(cands) + len(samples), "indices: equal")

# (d)
R = max(Fraction(ws, Vs) for (s, Vs, ws) in cands)
print("R = %d / %d" % (R.numerator, R.denominator))
# decimal of R to 15 places
q, r = divmod(R.numerator * 10 ** 15, R.denominator)
print("R = %d.%015d..." % (q // 10 ** 15, q % 10 ** 15))
claim = Fraction(14377386434, 10 ** 10)
ok = claim ** 72 >= R
print("1.4377386434^72 >= R :", ok, " (margin claim^72/R - 1 = %.3e)" % float(claim ** 72 / R - 1))
# R^(1/72): floor and ceiling at 15 decimals by exact bisection
S = 10 ** 15
lo, hi = S, 2 * S
while hi - lo > 1:
    mid = (lo + hi) // 2
    if Fraction(mid, S) ** 72 >= R:
        hi = mid
    else:
        lo = mid
print("R^(1/72) in (%d.%015d, %d.%015d]" % (lo // S, lo % S, hi // S, hi % S))
S10 = 10 ** 10
lo, hi = S10, 2 * S10
while hi - lo > 1:
    mid = (lo + hi) // 2
    if Fraction(mid, S10) ** 72 >= R:
        hi = mid
    else:
        lo = mid
print("smallest 10-decimal d with d^72 >= R: %d.%010d" % (hi // S10, hi % S10))
assert ok
print("ALL CHECKS PASSED")
