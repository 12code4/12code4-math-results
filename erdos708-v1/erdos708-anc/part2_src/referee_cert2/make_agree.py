#!/usr/bin/env python3
"""Referee agreement list (own choice, seed 708006), written to results/hall_dec3/referee_cert2/agree.tsv with a tag file.
Sets: ctrl (Entry 275 controls: 6 violators mask 63 + 3 mask-31 points), fb (off-list grid points where cert2 ran the exact
max-flow fallback), grid (40 off-list grid points 0.3-1.2 n^2, mask 63, incl. the largest 'big'), mk<m> (20 random work055
lines of each mask m != 32 with n <= 330), m32 (80 lines mask 32, n 228..360, + 20 with n 361..399), small (30 lines n <= 30),
f63 (30 lines n <= 250 with mask forced to 63), s2hi / s2lo (30 scan points each with the highest / lowest share of
Lemma-S2-skipped nodes), big (4 lines n >= 400)."""
import random, hashlib, collections
R = '/path/to/erdos-708/results/hall_dec3/referee_cert2/'
W = '/path/to/runs/pilot055/work055.tsv'
assert hashlib.sha256(open(W, 'rb').read()).hexdigest() == '7a3808be587537aabcdb714f4957ce123c222096b2f658d5804c127b175eed89'
rows = [tuple(map(int, l.split())) for l in open(W)]
rnd = random.Random(708006)
sel = collections.OrderedDict()
def add(tag, pts):
    for p in pts:
        if p not in sel: sel[p] = tag
add('ctrl', [(8,32,63),(8,36,63),(12,36,63),(12,40,63),(12,48,63),(16,64,63),(96,279,31),(128,372,31),(224,618,31)])
# grid results
g = {}
for l in open(R + 'grid_cert2.txt'):
    f = l.rstrip('\n').split('\t'); g[(int(f[0]), int(f[1]), int(f[2]))] = (f[3], float(f[4]))
gs = {}
for l in open(R + 'grid_cert2.txt.err'):
    f = l.split('\t'); gs[(int(f[0]), int(f[1]))] = f[2]
add('fb', sorted(k for k in g if int(gs[k[:2]].split('exact_cut_trials=')[1]) > 0))
cheap = [k for k in g if g[k][1] < 0.8]
bigs = sorted(cheap, key=lambda k: -int(g[k][0].split('big=')[1].split()[0]))[:10]
add('grid', bigs + rnd.sample(sorted(set(cheap) - set(bigs)), 30))
bym = collections.defaultdict(list)
for r in rows: bym[r[2]].append(r)
for m in sorted(bym):
    if m == 32: continue
    add('mk%d' % m, rnd.sample([r for r in bym[m] if r[0] <= 330], 20))
add('m32', rnd.sample([r for r in bym[32] if r[0] <= 360], 80) + rnd.sample([r for r in bym[32] if 361 <= r[0] <= 399], 20))
add('small', rnd.sample([r for r in rows if r[0] <= 30], 30))
add('f63', [(r[0], r[1], 63) for r in rnd.sample([r for r in rows if r[0] <= 250], 30)])
st = {}
for o in (0, 1):
    for l in open(R + 'scan_cert2_o%d.err' % o):
        f = l.split('\t'); st[(int(f[0]), int(f[1]))] = int(f[2].split()[0].split('=')[1])
sc = {}
for o in (0, 1):
    for l in open(R + 'scan_cert2_o%d.txt' % o):
        f = l.split('\t'); k = (int(f[0]), int(f[1]), int(f[2])); nodes = int(f[3].split('nodes=')[1].split()[0])
        if k[2] & 32 and nodes > 1000: sc[k] = st[k[:2]] / nodes
o = sorted(sc, key=lambda k: sc[k])
add('s2lo', o[:30]); add('s2hi', o[-30:])
add('big', rnd.sample([r for r in bym[32] if 400 <= r[0] <= 470], 3) + rnd.sample([r for r in rows if r[0] >= 500], 1))
with open(R + 'agree.tsv', 'w') as f, open(R + 'agree_tags.tsv', 'w') as t:
    for p, tag in sel.items(): f.write('%d %d %d\n' % p); t.write('%d %d %d\t%s\n' % (p + (tag,)))
print(len(sel), collections.Counter(sel.values()))
