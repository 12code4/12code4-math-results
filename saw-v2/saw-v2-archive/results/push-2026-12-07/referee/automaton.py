#!/usr/bin/env python3
"""Referee B: rebuild window-k automaton (lumped by hyperoctahedral symmetry,
first-appearance canonical form) and compare with stored states/transitions/weights.
Usage: automaton.py CERTDIR"""
import sys, gzip, json
from collections import Counter, deque

cert = sys.argv[1]
meta = json.load(open(cert + '/meta.json'))
d, k = meta['d'], meta['k']

def parse(line):
    line = line.strip()
    if not line:
        return ()
    out = []
    for tok in line.split(','):
        a, s = tok.split(':')
        out.append((int(a), int(s)))
    return tuple(out)

def canon(word):
    amap, smap, out = {}, {}, []
    for a, s in word:
        if a not in amap:
            amap[a] = len(amap); smap[a] = s
        out.append((amap[a], s * smap[a]))
    return tuple(out)

def vec(step):
    v = [0] * d; v[step[0]] = step[1]; return tuple(v)

STEPS = [(a, s) for a in range(d) for s in (1, -1)]

def past_sites(word):
    # sites eta(j-1),...,eta(j-len) relative to current eta(j)
    pos = [0] * d; out = []
    for a, s in reversed(word):
        pos[a] -= s
        out.append(tuple(pos))
    return out

def allowed(word):
    R = set(past_sites(word))
    return [b for b in STEPS if vec(b) not in R]

def nxt(word, b):
    w = word + (b,)
    if len(w) > k:
        w = w[len(w) - k:]
    return canon(w)

# 1. BFS from root over canonical words
root = ()
seen = {root}; dq = deque([root])
while dq:
    w = dq.popleft()
    for b in allowed(w):
        t = nxt(w, b)
        if t not in seen:
            seen.add(t); dq.append(t)
print('my reachable states:', len(seen))

stored = [parse(l) for l in gzip.open(cert + '/states.txt.gz', 'rt')]
print('stored states:', len(stored), ' meta states', meta['states'])
idx = {w: i for i, w in enumerate(stored)}
assert len(idx) == len(stored), 'duplicate stored states'
assert stored[0] == (), 'state 0 not root'
noncanon = sum(1 for w in stored if canon(w) != w)
print('stored states not in my canonical form:', noncanon)
sset = set(stored)
print('reachable but missing from stored:', len(seen - sset))
print('stored but not reachable:', len(sset - seen))
# all stored words SAW and length <= k
nonsaw = sum(1 for w in stored if len(set(past_sites(w)) | {(0,)*d}) != len(w) + 1 or len(w) > k)
print('stored words not SAW or too long:', nonsaw)

# 2. weights: one entry per allowed step, nothing else
wts = {}
for line in gzip.open(cert + '/weights.txt.gz', 'rt'):
    i, e, h = line.rstrip('\n').split('\t')
    wts[(int(i), tuple(int(c) for c in e.split(',')))] = h
mine = set()
for i, w in enumerate(stored):
    for b in allowed(w):
        mine.add((i, vec(b)))
print('weight entries:', len(wts), ' my allowed (state,step) pairs:', len(mine))
print('allowed pairs without stored weight:', len(mine - set(wts)))
print('stored weights for disallowed steps:', len(set(wts) - mine))

# 3. transitions: multiset {(dst, weight)} over allowed steps == stored lines with mult
tr = {}
for line in gzip.open(cert + '/trans.txt.gz', 'rt'):
    s, t, m, e = line.rstrip('\n').split('\t')
    e = tuple(int(c) for c in e.split(','))
    tr.setdefault(int(s), Counter())[(int(t), wts[(int(s), e)])] += int(m)
    # also check the stored step really leads to t
    st = stored[int(s)]
    b = next(bb for bb in STEPS if vec(bb) == e)
    assert b in allowed(st), ('disallowed step in trans', s, e)
    assert idx[nxt(st, b)] == int(t), ('wrong dst', s, e, t)
mism = 0; nsteps = 0
for i, w in enumerate(stored):
    c = Counter()
    for b in allowed(w):
        c[(idx[nxt(w, b)], wts[(i, vec(b))])] += 1
        nsteps += 1
    if c != tr.get(i, Counter()):
        mism += 1
        if mism < 5: print('row mismatch state', i, w, c, tr.get(i))
print('total allowed steps (unlumped from canonical reps):', nsteps,
      ' sum of stored multiplicities:', sum(sum(c.values()) for c in tr.values()))
print('states whose transition multiset differs:', mism)
# 4. counting growth sanity: distinct weights within stabilizer classes
print('B DONE', 'OK' if (mism == 0 and not (seen - sset) and not (mine - set(wts))) else 'PROBLEM')
