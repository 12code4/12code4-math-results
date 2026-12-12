# Fresh referee: diagnostics for the failure certificates (which condition fails at each grid point), and a
# negative control (a passing piece must NOT be certified failing).
import sys
from fractions import Fraction as F
import d4pu_ref as D
def why(mode, c, n, j):
    row = D.Row(F(c), n, mode, True); p = [q for q in row.pcs if q['j'] == j][0]
    c1f = sum(1 for T in D.TG if row.c1_failcert(p, T))
    c1ok = [T for T in D.TG if row.c1_cert(p, T)]
    print('%s c=%s n=%d piece %d: s=[%s,%s] rho=%s u=%s klo=%s kmax=%s empty=%s p5=%s' % (mode, c, n, j, p['sa'], p['sb'], p['rho'], p['u'], float(p['klo']), row.kmax, p['empty'], p['p5']))
    print('   T with Case 1 certified failing: %d of %d; least T with Case 1 certified: %s' % (c1f, len(D.TG), c1ok[0] if c1ok else None))
    if c1ok:
        T = c1ok[0]
        for lam in D.LAMS:
            print('   at T=%s lam=%s: C2 cert pass %s, C2 cert fail %s, float pass %s, top=%.3f' % (T, lam, row.c2_cert(p, T, lam), row.c2_failcert(p, T, lam), row.c2_float(p, T, lam), float(row.top(p, T))))
    print('   failcert_piece:', row.failcert_piece(p))
why('half', '1/2', 596, 309)
why('half', '1/2', 597, 309)
why('half', '1/2', 597, 310)
why('s38', '11/20', 473, 232)
why('s38', '11/20', 474, 232)
