"""For n in [NLO, NHI], list the M in [n^2, R0(n)^2) at which the per-modulus condition Q_d
of Lemma C3 fails for some admissible d (c3_lown.py gives R0; above R0^2 the analytic
bounds hold).  Usage: python3 c3_lown_fails.py NLO NHI"""
import sys
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from c3_lown import analytic_ok
from c3cond import spf_table, worst
lo, hi = int(sys.argv[1]), int(sys.argv[2])
for n in range(lo, hi + 1):
    R0 = n
    while not analytic_ok(n, R0): R0 += 1
    spf = spf_table(R0 * R0 + 1)
    bad = [M for M in range(n * n, R0 * R0) if (w := worst(n, M, 0, 'exact', spf)) and w[0] < 0]
    print(n, 'R0', R0, 'failing M:', len(bad), 'max', max(bad) if bad else None, bad[:12], '...' if len(bad) > 12 else '')
