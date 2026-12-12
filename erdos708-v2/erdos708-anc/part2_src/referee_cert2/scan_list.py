#!/usr/bin/env python3
"""Referee scan list: 4000 random work055 lines with n <= 300 (seed 708005), to find where Lemma Q fails (cert2 stats)."""
import random, hashlib, sys
W = '/path/to/runs/pilot055/work055.tsv'
assert hashlib.sha256(open(W, 'rb').read()).hexdigest() == '7a3808be587537aabcdb714f4957ce123c222096b2f658d5804c127b175eed89'
rows = [tuple(map(int, l.split())) for l in open(W)]
rnd = random.Random(708005)
pts = sorted(set(rnd.sample([r for r in rows if r[0] <= 300], 4000)))
with open(sys.argv[1], 'w') as f:
    for p in pts: f.write('%d %d %d\n' % p)
print(len(pts))
