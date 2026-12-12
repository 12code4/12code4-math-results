# vvstar: independent checker of the Lemma VV* certificate (note: notes/vvstar-claude-2026-12-04.md, section 3).
# Reads results/hall_dec3/vvstar/shapes_q<q>_S<S>.txt (written by vvstar_cert.py) and verifies, exactly:
#  (1) every listed shape is a primitive antichain, and the R value in the file is correct
#      (recomputed by a second formula: R = sum_{unordered pairs} 2(y_i + y_j)/s_ij / sum y_i, y = 1/v, s = (v+w)/gcd);
#  (2) closure (Lemma 3): for m = 2..q, every one-element tight extension of every listed size-(m-1) shape
#      (of (1,) for m = 2) that is an antichain is listed among the size-m shapes, after normalisation;
#  (3) the maximum of R over the listed size-q shapes is c_q, attained at the stated extremal shape;
#  (4) the component-bound inequalities of Lemma 2 for components of size < q:
#      size 1: 2(q-1)/S <= c_q;  size 2: 2/5 + 2(q-2)/S <= c_q;  size 3 (q = 4): c_3 + 2/S <= c_4 (c_3 from the q=3 run).
# No code is shared with vvstar_cert.py.  Exit status 0 iff everything holds.
import sys
from math import gcd
from fractions import Fraction as F

D = '/path/to/erdos-708/results/hall_dec3/vvstar'

def rval(V):
    num = F(0)
    for i in range(len(V)):
        for j in range(i + 1, len(V)):
            g = gcd(V[i], V[j]); s = (V[i] + V[j]) // g
            num += 2 * (F(1, V[i]) + F(1, V[j])) / s
    return num / sum(F(1, v) for v in V)

def is_prim_antichain(V):
    g = 0
    for v in V: g = gcd(g, v)
    if g != 1 or len(set(V)) != len(V) or list(V) != sorted(V): return False
    return not any(w % v == 0 for v in V for w in V if v != w)

def load(q, S):
    sh = {m: {} for m in range(2, q + 1)}
    for line in open('%s/shapes_q%d_S%d.txt' % (D, q, S)):
        if line.startswith('#'): continue
        m, Vs, r = line.rstrip('\n').split('\t')
        V = tuple(int(x) for x in Vs.split(','))
        assert len(V) == int(m)
        sh[int(m)][V] = F(r)
    return sh

def check(q, S, cq, ext, c3=None):
    ok = True
    sh = load(q, S)
    # (1)
    for m in sh:
        for V, r in sh[m].items():
            if not is_prim_antichain(V): print('  not a primitive antichain:', V); ok = False
            if rval(V) != r: print('  wrong R in file:', V, r, rval(V)); ok = False
    # (2) closure; tight ratio x/w = b/a in lowest terms with a, b >= 2 and a + b < S
    rats = [(a, b) for a in range(2, S) for b in range(2, S) if a + b < S and a != b and gcd(a, b) == 1]
    prev = {(1,)}
    for m in range(2, q + 1):
        miss = 0
        for W in prev:
            for w in W:
                for a, b in rats:
                    V = [a * x for x in W] + [b * w]
                    g = 0
                    for v in V: g = gcd(g, v)
                    V = tuple(sorted(v // g for v in V))
                    if len(set(V)) == len(V) and not any(y % x == 0 for x in V for y in V if x != y):
                        if V not in sh[m]: miss += 1
        if miss: print('  closure fails at size %d: %d extensions missing' % (m, miss)); ok = False
        prev = set(sh[m])
    # (3)
    mx = max(sh[q].values()); arg = sorted(V for V, r in sh[q].items() if r == mx)
    if mx != cq or ext not in arg: print('  max R over size-%d shapes = %s at %s, expected %s at %s' % (q, mx, arg, cq, ext)); ok = False
    # (4)
    tails = [('size 1', F(2 * (q - 1), S))]
    if q >= 3: tails.append(('size 2', F(2, 5) + F(2 * (q - 2), S)))
    if q == 4: tails.append(('size 3', c3 + F(2, S)))
    for nm, v in tails:
        if v > cq: print('  tail %s: %s > %s' % (nm, v, cq)); ok = False
    print('q=%d S=%d: %s; shapes per size %s; max R = %s attained only at %s; tails %s'
          % (q, S, 'ALL CHECKS PASS' if ok else 'FAILED', {m: len(sh[m]) for m in sh}, mx, arg,
             ', '.join('%s %s' % (nm, v) for nm, v in tails)))
    return ok

if __name__ == '__main__':
    c3, c4 = F(20, 31), F(6, 7)
    ok3 = check(3, 9, c3, (2, 3, 5))
    ok4 = check(4, 10, c4, (4, 6, 10, 15), c3=c3 if ok3 else None)
    sys.exit(0 if ok3 and ok4 else 1)
