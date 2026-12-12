import sys
sys.path.insert(0, sys.argv[1]); sys.path.insert(0, sys.argv[2])
import gs_table, gx_sets
N = int(sys.argv[3]); Om = gs_table.omega_table(N + 1); bad = 0; last = 0
for M in range(7, N + 1):
    a = [d for d in range(2, M + 1) if not gs_table.packable2(d, M, 6, Om)]
    b = [d for d in range(2, M + 1) if not gx_sets.packable(d, M, u=6, k=2)]
    if a != b: bad += 1; print("MISMATCH", M, a, b)
    if a: last = M
print("M 7..%d: mismatches %d, last M with GS(M;6) nonempty %d" % (N, bad, last))
