"""Erdős #708 (2026-12-13): lighter reduction than gx_dedupe_claude.py for large residues.
For each distinct demand vector e keep only the smallest M (a window of length M contains one of
length M' <= M, so max_I h is nonincreasing in the window length for fixed e; see
gx_dedupe_claude.py).  Output: representative 'a_1 .. a_n' per kept (M, e); summary on stderr."""
import sys
from collections import Counter
cache = {}
def F(x):
    if x in cache: return cache[x]
    f = Counter(); y = x; p = 2
    while p * p <= y:
        while y % p == 0: f[p] += 1; y //= p
        p += 1
    if y > 1: f[y] += 1
    cache[x] = f; return f
best = {}; nl = 0
for line in sys.stdin:
    t = line.split()
    if not t or t[0] != 'R': continue
    A = tuple(int(x) for x in t[2:] if not x.startswith('tv')); nl += 1
    e = Counter()
    for a in A: e.update(F(a))
    key = tuple(sorted(e.items())); M = A[-1]
    if key not in best or M < best[key][-1]: best[key] = A
print("# lines %d distinct e %d" % (nl, len(best)), file=sys.stderr)
for A in sorted(best.values(), key=lambda A: A[-1]): print(*A)
