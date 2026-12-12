"""Referee (paper read): per-n table of Q_d failures (count, M range, set of d) for n = 15..31, the R0 list
for n = 15..80, and Q'_d at EVERY admissible d and M in [n^2, R0^2) (not only where Q_d fails)."""
import ref_qd as Q, ref_qprime as P
R0s = []
for n in range(15, 81):
    R = n
    while not Q.partA_ok(n, R)[0]: R += 1
    R0s.append(R)
    if n > 31: continue
    fails = []; allq = 0; minall = None
    for M in range(n*n, R*R):
        sigma = Q.ceil_sqrt(M//n + 1); adm = P.admissible(n, M)
        for d, u, q in adm:
            s = P.qprime(n, M, d, u, q, adm)
            if s <= 0: allq += 1
            if minall is None or s < minall: minall = s
            if not P.qd_ok(n, M, d, u, q, sigma): fails.append((M, d))
    if fails:
        print(n, len(fails), '%d-%d' % (min(f[0] for f in fails), max(f[0] for f in fails)), sorted({f[1] for f in fails}),
              'Qprime-fail-anywhere', allq, 'min Qprime slack anywhere', float(minall))
    else: print(n, 0, 'Qprime-fail-anywhere', allq, 'min', float(minall))
print('R0 15..64:', R0s[:50]); print('R0==n for 65..80:', all(R0s[i] == 15+i for i in range(50, 66)))
