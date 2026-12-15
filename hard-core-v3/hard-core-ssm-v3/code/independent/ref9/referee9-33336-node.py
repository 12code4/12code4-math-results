#!/usr/bin/env python3
"""referee9 (2026-12-05): rigorous per-node factors alpha_{lambda,q}(d), d = 1..5, for 3^4.6
(lambda = 2, q = 131/80), written from draft.tex Section 3 only.
  Psi_d(t) = G(lam*prod(1-t_i))^{q/2} * (sum t_i^p)^{q/a},  G(F) = F/(1+F),  a = q/(q-1), p = a/2.
Part A: xi_q(k), k = 1..6, enclosed by the unique-critical-point argument:
  h_k(t) = t*G(lam(1-t)^k) has h'/h = 1/t - k/((1-t)(1+F)), whose sign is that of
  g(t) = (1-t)(1+lam(1-t)^k) - k t, strictly decreasing on (0,1) with g(0)=1+lam>0, g(1)=-k<0.
  So sup h = h(t*) for the unique root t*; a bracket [tl,tr] with g(tl)>0>g(tr) (interval-checked)
  encloses t*, and h over [tl,tr] (interval) encloses sup h.  Lower bound for alpha(d) at a point.
Part B: branch and bound on the FULL cube [0,1]^d (sorted region t_1>=...>=t_d by symmetry), no
  two-value reduction.  Box bound = min(endpoint bound, mean-value bound on log Psi with interval
  gradient d_i log Psi = (q/2)[t_i^{p-1}/S - 1/((1+F)(1-t_i))]).  Where the interval gradient in a
  coordinate has constant sign the box is collapsed to the corresponding face (sup is attained there);
  collapsed faces are bounded in full (no sorted-region discard).  Target P/2^40.
Usage: [LAMBDA=num/den] referee9-33336-node.py A | pad | B d P   ([BEST=1] best-first, for sabotage runs)
       referee9-33336-node.py A            (xi enclosures and sharp integers)
       referee9-33336-node.py B d P        (prove sup Psi_d <= P/2^40 on the full cube)"""
import sys, time, heapq, itertools
from mpmath import iv, mp, mpf
import os
iv.prec = 120; mp.prec = 120
_ln, _ld = (int(x) for x in os.environ.get('LAMBDA', '2/1').split('/'))
LAM = iv.mpf(_ln)/_ld; Q = iv.mpf(131)/80
A_ = Q/(Q-1); P_ = A_/2
QH = Q/2; QA = Q/A_          # q/2, q/a
PM1 = P_ - 1
TWO40 = iv.mpf(2)**40

def h_iv(t, k):
    F = LAM*(1-t)**k
    return t*F/(1+F)
def xi_enclose(k):
    g = lambda t: (1-t)*(1+LAM*(1-t)**k) - k*t
    a, b = mpf(0), mpf(1)
    for _ in range(110):
        m = (a+b)/2
        gm = g(iv.mpf(m))
        if mpf(gm.a) > 0: a = m
        elif mpf(gm.b) < 0: b = m
        else: break
    assert mpf(g(iv.mpf(a)).a) > 0 and mpf(g(iv.mpf(b)).b) < 0
    T = iv.mpf([a, b])
    up = (k**(Q-1))*h_iv(T, k)**QH          # encloses xi(k) (sup over the bracket)
    m = (a+b)/2
    lo = (k**(Q-1))*h_iv(iv.mpf(m), k)**QH  # value at a point: rigorous lower bound
    return mpf(lo.a), mpf(up.b), (a, b)

def psi_point(t):   # interval value of Psi_d at a point (list of mpf)
    F = LAM; S = iv.mpf(0)
    for x in t: F = F*(1-iv.mpf(x)); S = S + iv.mpf(x)**P_
    return (F/(1+F))**QH * S**QA

def partA():
    print('lambda=%d/%d q=131/80 a=%s p=%s' % (_ln, _ld, mp.nstr(mpf(A_.mid), 15), mp.nstr(mpf(P_.mid), 15)))
    xs = []
    for k in range(1, 7):
        lo, up, br = xi_enclose(k)
        xs.append((lo, up))
        # cross-check: Psi_k at the equal point (t*,..,t*) equals xi(k)
        tm = (br[0]+br[1])/2
        pv = psi_point([tm]*k)
        print('xi(%d) in [%s, %s]  t* in [%s, %s]  Psi_%d(t*,..,t*) in [%s, %s]  2^40*xi = %s' % (
            k, mp.nstr(lo, 25), mp.nstr(up, 25), mp.nstr(br[0], 15), mp.nstr(br[1], 15), k,
            mp.nstr(mpf(pv.a), 25), mp.nstr(mpf(pv.b), 25), mp.nstr(up*2**40, 22)))
    print('\nsharp integers under alpha(d) = max_{k<=d} xi(k)  (upper bound proved separately in Part B):')
    for d in range(1, 6):
        up = max(x[1] for x in xs[:d]); lo = max(x[0] for x in xs[:d])
        Pst = int(mp.ceil(up*2**40))
        assert lo*2**40 > Pst - 1, 'sharpness not resolved'
        print('d=%d  P*=%d   2^40*alpha(d) in [%s, %s]   P*-1 < 2^40*alpha(d) (rigorous lower bound at a point); proved LOWER integer floor(2^40*lo) = %d' % (
            d, Pst, mp.nstr(lo*2**40, 18), mp.nstr(up*2**40, 18), int(mp.floor(lo*2**40))))

def partB(d, P, maxboxes=50_000_000):
    T = iv.mpf(P)/TWO40; logT = iv.log(T)
    t0 = time.time()
    best_first = os.environ.get('BEST') == '1'   # sabotage runs: explore the largest upper bound first
    cnt = itertools.count()
    stack = [(0, next(cnt), [mpf(0)]*d, [mpf(1)]*d, False)]
    nbox = 0; nend = 0; nmv = 0; nsorted = 0; ncoll = 0
    best_lower = mpf(0)
    def push(key, lo, hi, fl):
        if best_first: heapq.heappush(stack, (key, next(cnt), lo, hi, fl))
        else: stack.append((key, next(cnt), lo, hi, fl))
    while stack:
        _, _, lo, hi, collapsed = heapq.heappop(stack) if best_first else stack.pop(); nbox += 1
        if nbox > maxboxes: print('ABORT too many boxes'); return False
        # discard boxes containing no sorted point (only for boxes that are subsets of the original
        # box family; a face obtained by a monotonicity collapse must be bounded in full)
        if not collapsed and any(hi[i] < lo[i+1] for i in range(d-1)): nsorted += 1; continue
        # endpoint bound
        F = LAM; S = iv.mpf(0)
        for i in range(d): F = F*(1-iv.mpf(lo[i])); S = S + iv.mpf(hi[i])**P_
        U = (F/(1+F))**QH * S**QA
        if mpf(U.b) <= mpf(T.a): nend += 1; continue
        key = -float(mpf(U.b))
        # mean-value bound on log Psi (needs S>0 on the box and t<1, where Psi is C^1)
        Slo = sum(lo[i] for i in range(d))
        if Slo > 0 and max(hi) < 1:
            # interval gradient of log Psi over the box
            Fb = LAM; Sb = iv.mpf(0); tb = []
            for i in range(d):
                ti = iv.mpf([lo[i], hi[i]]); tb.append(ti)
                Fb = Fb*(1-ti); Sb = Sb + ti**P_
            gr = [QH*(tb[i]**PM1/Sb - 1/((1+Fb)*(1-tb[i]))) for i in range(d)]
            # monotonicity: if d_i log Psi < 0 on the whole box, sup is on the face t_i = lo_i (> 0: hi_i)
            lo = list(lo); hi = list(hi)
            for i in range(d):
                if hi[i] > lo[i]:
                    if mpf(gr[i].b) < 0: hi[i] = lo[i]; collapsed = True; ncoll += 1
                    elif mpf(gr[i].a) > 0: lo[i] = hi[i]; collapsed = True; ncoll += 1
            c = [(lo[i]+hi[i])/2 for i in range(d)]
            Fc = LAM; Sc = iv.mpf(0)
            for x in c: Fc = Fc*(1-iv.mpf(x)); Sc = Sc + iv.mpf(x)**P_
            lc = QH*iv.log(Fc/(1+Fc)) + QA*iv.log(Sc)
            inc = iv.mpf(0)
            for i in range(d):   # the gradient enclosure of the larger box is valid on the face
                m = max(abs(mpf(gr[i].a)), abs(mpf(gr[i].b)))
                inc = inc + m*(hi[i]-lo[i])/2
            if mpf((lc + inc).b) <= mpf(logT.a): nmv += 1; continue
            key = max(key, -float(mpf(iv.exp(lc + inc).b)))
            # rigorous lower value at the centre: detects a false target
            v = mpf(iv.exp(lc).a)
            if v > best_lower: best_lower = v
            if v > mpf(T.b): print('FAIL: Psi_%d(c) > target at c=%s' % (d, [mp.nstr(x, 12) for x in c])); return False
        # split widest
        j = max(range(d), key=lambda i: hi[i]-lo[i])
        m = (lo[j]+hi[j])/2
        l2 = list(lo); h2 = list(hi); h2[j] = m; l2[j] = m
        push(key, lo, h2, collapsed); push(key, l2, hi, collapsed)
    print('d=%d target P=%d: PASS  boxes=%d (endpoint-pruned %d, mean-value-pruned %d, unsorted %d, monotone collapses %d)  best centre value*2^40=%s  %.1fs' % (
        d, P, nbox, nend, nmv, nsorted, ncoll, mp.nstr(best_lower*2**40, 18), time.time()-t0))
    sys.stdout.flush()
    return True

if __name__ == '__main__':
    if sys.argv[1] == 'A': partA()
    elif sys.argv[1] == 'B': partB(int(sys.argv[2]), int(sys.argv[3]))

def padded_lower():
    """rigorous lower bounds 2^40*Psi_d(t*,t*,t*,0,..,0) for d = 3,4,5 (t* = midpoint of the xi(3) bracket)"""
    lo, up, br = xi_enclose(3); tm = (br[0]+br[1])/2
    for d in (3, 4, 5):
        v = psi_point([tm]*3 + [mpf(0)]*(d-3))
        print('Psi_%d(t*,t*,t*,0..) * 2^40 >= %s  (> 401323734609 = P*-1: %s)' % (d, mp.nstr(mpf(v.a)*2**40, 20), mpf(v.a)*2**40 > 401323734609))
if __name__ == '__main__' and sys.argv[1] == 'pad': padded_lower()
