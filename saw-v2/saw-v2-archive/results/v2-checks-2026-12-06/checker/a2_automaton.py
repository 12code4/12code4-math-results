#!/usr/bin/env python3
"""A2: rebuild the lumped k-window SAW automaton on Z^d from its definition and compare
with the stored certificate.

Definition (notes Sec. 3/4): state = the last min(j,k) steps of the walk, modulo the
hyperoctahedral group (d! 2^d symmetries). A step b is allowed from word s iff the new site
is not one of the sites of the window (b not in R(s) where R(s) = {P_i - P_m: i<m},
P_i the partial sums of s). Successor = last k steps of s+b, canonicalised.
Canonical form used here: relabel axes in order of first appearance, sign + at first
appearance ("first-appearance form"); this is a class invariant for the hyperoctahedral group.
(We also check it is literally the stored string.)

Checks:
 - set of canonical states == stored states (each stored word must already be canonical);
 - for each stored state, the multiset {(canon(dst), allowed step b)} equals the stored
   transitions (dst, mult, e) after grouping;  every stored e is an allowed step;
 - each stored (state, e) weight key corresponds to an allowed step and every allowed step
   from the state has a weight key;
 - for merged steps (mult>1), all steps in the group are images of e under the stabiliser of
   the state word (so that w(s,b) = w(s,e) by symmetry) -- reported, and anyway A3 checks
   the weights of all allowed steps directly.
Also writes the per-state taboo sets for A3.
Usage: python3 -I a2_automaton.py DIR
"""
import sys, gzip, json, itertools
from collections import Counter, defaultdict


def parse_word(line, d):
    if line == '':
        return ()
    out = []
    for st in line.split(','):
        a, s = st.split(':')
        a, s = int(a), int(s)
        assert 0 <= a < d and s in (1, -1)
        out.append((a, s))
    return tuple(out)


def fmt_word(w):
    return ','.join(f'{a}:{s}' for a, s in w)


def canon(w):
    perm = {}
    sign = {}
    out = []
    for a, s in w:
        if a not in perm:
            perm[a] = len(perm)
            sign[a] = s
        out.append((perm[a], s * sign[a]))
    return tuple(out)


def vec(step, d):
    v = [0] * d
    v[step[0]] = step[1]
    return tuple(v)


def sites(w, d):
    P = [tuple([0] * d)]
    for a, s in w:
        q = list(P[-1]); q[a] += s; P.append(tuple(q))
    return P


def allowed(w, d):
    P = sites(w, d)
    cur = P[-1]
    past = set(P[:-1])
    res = []
    for a in range(d):
        for s in (1, -1):
            q = list(cur); q[a] += s
            if tuple(q) not in past:
                res.append((a, s))
    return res


def taboo(w, d):
    P = sites(w, d)
    cur = P[-1]
    return [tuple(p[i] - cur[i] for i in range(d)) for p in P[:-1]]


def build(d, k):
    root = ()
    idx = {root: 0}
    order = [root]
    trans = []
    i = 0
    while i < len(order):
        w = order[i]
        for b in allowed(w, d):
            nw = (w + (b,))[-k:]
            c = canon(nw)
            if c not in idx:
                idx[c] = len(order); order.append(c)
            trans.append((w, c, b))
        i += 1
    return order, trans


def b_ax(b):
    return [i for i in range(len(b)) if b[i] != 0][0]


def stabiliser_images(w, e, d):
    """all g(e) for g in the hyperoctahedral group with g(w) == w (as a word)."""
    imgs = set()
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product((1, -1), repeat=d):
            ok = all((perm[a], s * signs[a]) == (perm[a], s * signs[a]) for a, s in w)
            gw = tuple((perm[a], s * signs[a]) for a, s in w)
            if gw == w:
                imgs.add((perm[e[0]], e[1] * signs[e[0]]))
    return imgs


def main(dirn):
    meta = json.load(open(dirn + '/meta.json'))
    d, k = meta['d'], meta['k']
    with gzip.open(dirn + '/states.txt.gz', 'rt') as f:
        lines = f.read().split('\n')
    lines = lines[:meta['states']]
    st = [parse_word(l, d) for l in lines]
    for w, l in zip(st, lines):
        assert canon(w) == w, ('stored state not in first-appearance form', l)
        assert len(w) <= k
    sidx = {w: i for i, w in enumerate(st)}
    assert len(sidx) == len(st), 'duplicate states'
    order, mytrans = build(d, k)
    print(f'd={d} k={k}: rebuilt {len(order)} states, {len(mytrans)} (state,step) pairs; stored {len(st)} states')
    assert set(order) == set(st), ('state sets differ', len(set(order) ^ set(st)))
    print('state sets identical: True')
    # my transitions grouped
    mine = defaultdict(Counter)   # state idx -> Counter of dst idx
    mysteps = defaultdict(dict)   # state idx -> {stepvec: dst}
    for w, c, b in mytrans:
        mine[sidx[w]][sidx[c]] += 1
        mysteps[sidx[w]][vec(b, d)] = sidx[c]
    stored = defaultdict(Counter)
    lines_by_st = defaultdict(list)
    bad = 0
    merged_groups = 0
    nonstab = 0
    with gzip.open(dirn + '/trans.txt.gz', 'rt') as f:
        for l in f:
            if not l.strip():
                continue
            s, t, m, e = l.rstrip('\n').split('\t')
            s, t, m = int(s), int(t), int(m)
            e = tuple(int(c) for c in e.split(','))
            stored[s][t] += m
            if e not in mysteps[s] or mysteps[s][e] != t:
                bad += 1
            lines_by_st[(s, t)].append((e, m))
    # merged lines: every stored line (s,t,m,e) must be exactly one stabiliser orbit of e (size m),
    # inside the set of allowed steps of s leading to t; together the lines must cover that set.
    for (s, t), lst in lines_by_st.items():
        grp = {(b_ax(b), b[b_ax(b)]) for b, dd in mysteps[s].items() if dd == t}
        covered = set()
        for e, m in lst:
            if m > 1:
                merged_groups += 1
            orb = stabiliser_images(st[s], (b_ax(e), e[b_ax(e)]), d)
            if len(orb) != m or not orb <= grp or (orb & covered):
                nonstab += 1
            covered |= orb
        if covered != grp:
            nonstab += 1
    print('stored (src, e) pairs not matching my (allowed step, dst):', bad)
    diff = sum(1 for s in range(len(st)) if mine[s] != stored[s])
    print('states whose (dst -> total mult) differ from rebuild:', diff)
    print('merged transitions (mult>1):', merged_groups, '; of these, groups not equal to the stabiliser orbit of e:', nonstab)
    # weight keys
    wk = defaultdict(set)
    with gzip.open(dirn + '/weights.txt.gz', 'rt') as f:
        for l in f:
            if not l.strip():
                continue
            i, e, h = l.rstrip('\n').split('\t')
            wk[int(i)].add(tuple(int(c) for c in e.split(',')))
    wbad = sum(1 for s in range(len(st)) if wk[s] != set(mysteps[s].keys()))
    print('states whose weight keys != allowed steps:', wbad)
    # dump taboo sets for A3
    with open(f'taboo_d{d}_k{k}.json', 'w') as f:
        json.dump([{'R': taboo(w, d), 'steps': sorted(mysteps[i].keys())} for i, w in enumerate(st)], f)
    return bad == 0 and diff == 0 and wbad == 0 and nonstab == 0


if __name__ == '__main__':
    print('ALL OK' if main(sys.argv[1]) else 'MISMATCH')
