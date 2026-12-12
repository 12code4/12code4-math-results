# Fresh referee: GS-feasible (n, M) above the band start (n >= 290) in 0.6 n^2 <= M < 0.65 n^2, for an all-types
# (mask 63) run of fcheck.c that does not rely on any proof row.  Feasibility by the lab's definition (gscore.is_gs).
import sys
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3')
import gscore
def cdiv(a, b): return -(-a // b)
out = []
for n in map(int, sys.argv[1].split(',')):
    r = 2 * n - 2; ps = gscore.primes_upto(r)
    lo, hi = cdiv(3 * n * n, 5), cdiv(13 * n * n, 20) - 1
    a = next(M for M in range(lo, hi + 1) if gscore.is_gs(M, M, r, ps))
    b = next(M for M in range(hi, lo - 1, -1) if gscore.is_gs(M, M, r, ps))
    out += [(n, a), (n, b)]
for n, M in out: print('%d\t%d\t63' % (n, M))
