"""Referee 2: input for enum_referee2.c built from gs_def_referee2.py's own GS and H_p (no lab code).
usage: python3 enum_prep_referee2.py r n > file"""
import sys
r, n = int(sys.argv[1]), int(sys.argv[2])
sys.argv = ['x', str(r), str(n), '/dev/null']
import io, contextlib
src = open(__file__.replace('enum_prep_referee2.py', 'gs_def_referee2.py')).read()
src = src.split('# compare with prep')[0]
exec(compile(src, 'gs', 'exec'))
ps = [p for p in primes if p <= r]
out = []
for L in range(2, LMAX + 1):
    G = GS(L)
    if L not in G or len(G) < n: continue
    assert all(max(fac(d)) <= r for d in G)
    out.append("%d %d %s" % (L, len(G), " ".join(map(str, G))))
    for p in ps:
        tot = sum(fac(d).get(p, 0) for d in G)     # generous: total over all of GS
        out.append("%d %d %s" % (p, tot, " ".join(str(Hp(p, e, L) if e else 0) for e in range(tot + 1))))
print(len(ps))
print("\n".join(out))
