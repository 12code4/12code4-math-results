"""Exact check of a certificate for the check4 system (no floats in the check).

usage: python3 certify.py DAGDIR CERTFILE INVX0 K
  INVX0 : rational p/q (the claimed bound 1/x0, e.g. 56859/10000)
  CERTFILE : one positive integer per variable (y_v = n_v / 2^K), or one hex
             float per variable (then n_v = ceil(y_v 2^K) + 1, done exactly)

Checks  Phi_v(x0, y) <= y_v  for every variable v, where Phi_v is the
polynomial of eq. (sys) (expanded polynomial = sum over DAG paths, evaluated
here exactly through the DAG by distributivity).  With Lemma 'Supersolution'
and eq. (dom) this gives n A(n) <= y_root * (1/x0)^n, hence lambda <= 1/x0.
"""
import sys
import time
import numpy as np
from fractions import Fraction
import cdag

CH = 1 << 20


def check(dagdir, certfile, invx0, K):
    S, info = cdag.load(dagdir)
    p, q = (int(a) for a in invx0.split('/'))      # 1/x0 = p/q, x0 = q/p
    ynum = []
    for l in open(certfile):
        l = l.strip()
        if not l:
            continue
        if 'p' in l:        # hex float y_v (from gsolve certaa): n_v = ceil(y_v 2^K) + 1, exactly
            fr = Fraction(float.fromhex(l)) * (1 << K)
            ynum.append(-((-fr.numerator) // fr.denominator) + 1)
        else:
            ynum.append(int(l))
    assert len(ynum) == S.nv, (len(ynum), S.nv)
    assert all(a > 0 for a in ynum)
    rv = S.root_var
    assert info['type_root'][info['var_type'][rv]] == 1 and int(info['var_exit'][rv]) == 0
    two = 1 << K
    lev = S.node_level
    P = [0] * S.nn
    for a in np.nonzero(lev == 0)[0].tolist():
        P[a] = 1
    t0 = time.time()
    for L, (s, d, v) in enumerate(S.levels):
        assert np.all(lev[s] == L) and np.all(lev[d] == L + 1)
        for c in range(0, len(s), CH):
            for a, b, w in zip(s[c:c + CH].tolist(), d[c:c + CH].tolist(), v[c:c + CH].tolist()):
                P[b] += P[a] * (two if w < 0 else ynum[w])
        print('  level %d: %d edges (%.0fs)' % (L, len(s), time.time() - t0), flush=True)
    # node at level L holds P * 2^(K L).  Need  x0 * sum P <= y:
    #   q * sum_e P_e 2^(K (Lmax - L_e)) * 2^K  <=  p * n_v * 2^(K Lmax)
    Lmax = len(S.levels)
    acc = [0] * S.nv
    en, ev = S.end_node.tolist(), S.end_var.tolist()
    lv = lev[S.end_node].tolist()
    for e, v, L in zip(en, ev, lv):
        acc[v] += P[e] << (K * (Lmax - L))
    bad = 0
    worst = Fraction(0)
    wv = -1
    for v in range(S.nv):
        lhs = q * acc[v] << K
        rhs = (p * ynum[v]) << (K * Lmax)
        if lhs > rhs:
            bad += 1
        r = Fraction(lhs, rhs)
        if r > worst:
            worst, wv = r, v
    return bad, worst, wv, S.nv, Fraction(ynum[rv], two)


if __name__ == '__main__':
    dagdir, cert, invx0, K = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    bad, worst, wv, nv, yroot = check(dagdir, cert, invx0, K)
    print('variables %d, violated %d, worst ratio Phi_v(x0,y)/y_v = %.10f (var %d), y_root = %.6f'
          % (nv, bad, float(worst), wv, float(yroot)))
    print('CERTIFICATE VALID: lambda <= %s' % invx0 if bad == 0 else 'CERTIFICATE INVALID')
    sys.exit(0 if bad == 0 else 1)
