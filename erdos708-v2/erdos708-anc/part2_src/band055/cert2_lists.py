#!/usr/bin/env python3
"""Agreement lists for cert2 vs cert.c (notes/cert2-claude-2026-12-05.md section 3).  Deterministic (seed 20261205).
Writes into results/hall_dec3/band055/cert2/:
  agree_a_n120.tsv   every line of work055 with n <= 120
  agree_b_rand.tsv   320 random points: n uniform over the distinct n of work055 with n > 120, then a uniform line of that n
  agree_c_slow30.tsv the 30 slowest pilot points (pilot_out055.txt, cert.c at 88fd6a02)
  agree_d_ctrl.tsv   negative controls of Entry 275 (referee_060_fresh/neg_in.tsv: known violators, mask 63; three mask-31 points)
  agree_e_m63.tsv    100 random work055 points with n <= 250, mask forced to 63 (all six types)
  heavy_365_464.tsv  pilot points with 365 <= n <= 464 (for the speed measurement; cert.c times from the pilot)"""
import random, collections, hashlib
R = '/path/to/erdos-708/results/hall_dec3'
W = '/path/to/runs/pilot055/work055.tsv'
assert hashlib.sha256(open(W, 'rb').read()).hexdigest() == '7a3808be587537aabcdb714f4957ce123c222096b2f658d5804c127b175eed89'
O = R + '/band055/cert2/'
rows = [tuple(map(int, l.split())) for l in open(W)]
rnd = random.Random(20261205)
def wr(name, pts):
    with open(O + name, 'w') as f:
        for p in pts: f.write('%d %d %d\n' % p)
    print(name, len(pts))
wr('agree_a_n120.tsv', [r for r in rows if r[0] <= 120])
byn = collections.defaultdict(list)
for r in rows: byn[r[0]].append(r)
ns = sorted(n for n in byn if n > 120)
pts = set()
while len(pts) < 320:
    n = rnd.choice(ns); pts.add(rnd.choice(byn[n]))
wr('agree_b_rand.tsv', sorted(pts))
pil = [l.rstrip('\n').split('\t') for l in open(R + '/band055/pilot/pilot_out055.txt')]
pil.sort(key=lambda f: -float(f[4]))
wr('agree_c_slow30.tsv', [tuple(map(int, f[:3])) for f in pil[:30]])
wr('agree_d_ctrl.tsv', [tuple(map(int, l.split())) for l in open(R + '/referee_060_fresh/neg_in.tsv') if l.strip()])
small = [r for r in rows if r[0] <= 250]
wr('agree_e_m63.tsv', sorted(set((r[0], r[1], 63) for r in rnd.sample(small, 100))))
wr('heavy_365_464.tsv', sorted(tuple(map(int, f[:3])) for f in pil if 365 <= int(f[0]) <= 464))
