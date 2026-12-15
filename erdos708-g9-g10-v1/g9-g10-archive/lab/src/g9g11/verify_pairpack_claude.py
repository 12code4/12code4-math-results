#!/usr/bin/env python3
"""verify_pairpack_claude.py -- independent re-check of pairpack_cert_claude.c certificates (Entry 284).
Reads OK lines "OK M=<M> ... slots: d_1 ... d_k set: a_1 ... a_n" and checks, from scratch:
  k <= T, M == max(set), 1 < d_j <= M,
  (C) for every prime l: sum_j v_l(d_j) >= v_l(prod set),
  (P) an order exists in which each slot j has floor(M/d_j) > m_j + sum_{t'} min(m_{j,t'}, ceil(M/lcm(d_j,d_t')))
      over the slots before j (m_j: same modulus; t': other moduli sharing a prime with d_j; ceil(M/L) := 1 if L >= M).
      Checked by repeatedly removing a slot that satisfies the condition against ALL remaining slots and placing it
      last (if some valid order exists, this always succeeds; removal only weakens the others' conditions).
Usage: verify_pairpack_claude.py [T] < pairpack_output     (prints counts; exits 1 on any bad certificate)"""
import sys
from math import gcd
from collections import Counter

def factor(n):
    f = Counter(); d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] += 1; n //= d
        d += 1 if d == 2 else 2
    if n > 1: f[n] += 1
    return f

def ceil_mult(M, L):            # max number of multiples of L in M consecutive integers
    return 1 if L >= M else -(-M // L)

def check(M, ds, A, T):
    # referee fix R2 (2026-12-14): the set must be an n-set of distinct integers >= 2 (default n = 9)
    if len(A) != NSET or len(set(A)) != len(A) or min(A) < 2: return 'set'
    if M != max(A) or len(ds) > T or any(d <= 1 or d > M for d in ds): return 'shape'
    need = Counter()
    for a in A: need.update(factor(a))
    have = Counter()
    for d in ds: have.update(factor(d))
    if any(have[l] < e for l, e in need.items()): return 'cover'
    rest = list(ds)
    while rest:
        for i, d in enumerate(rest):
            others = rest[:i] + rest[i + 1:]
            c = Counter(others)
            blocked = c[d]
            for t, m in c.items():
                if t != d and gcd(t, d) > 1:
                    blocked += min(m, ceil_mult(M, t // gcd(t, d) * d))
            if M // d > blocked:
                rest = others; break
        else:
            return 'peel'
    return 'ok'

# usage: verify_pairpack_claude.py [T] [--n N] [--leaves FILE]
#   --leaves FILE: leaf lines "L M a1..an"; every OK set must be one of them (referee fix R3), and the leaves
#   without a valid certificate are written to FILE.uncert (these, and only these, go to the exact checker).
args = sys.argv[1:]; NSET = 9; leaves = None
if '--n' in args: i = args.index('--n'); NSET = int(args[i + 1]); del args[i:i + 2]
if '--leaves' in args: i = args.index('--leaves'); leaves = args[i + 1]; del args[i:i + 2]
T = int(args[0]) if args else 12
leafset = None
if leaves:
    leafset = {}
    for ln in open(leaves):
        if ln.startswith('L'):
            v = list(map(int, ln.split()[1:]))
            leafset[(v[0], tuple(sorted(v[1:])))] = ln
certified = set()
res = Counter(); bad = 0
for line in sys.stdin:
    if not line.startswith('OK'): continue
    head, rest = line.split('slots:')
    ds_s, A_s = rest.split('set:')
    M = int(head.split('M=')[1].split()[0])
    A = list(map(int, A_s.split()))
    r = check(M, list(map(int, ds_s.split())), A, T)
    if r == 'ok' and leafset is not None:
        key = (M, tuple(sorted(A)))
        if key not in leafset: r = 'notleaf'
        else: certified.add(key)
    res[r] += 1
    if r != 'ok':
        bad += 1; print('BAD', r, line.strip())
print('verified', dict(res))
if leafset is not None:
    unc = [ln for k, ln in leafset.items() if k not in certified]
    open(leaves + '.uncert', 'w').writelines(unc)
    print('leaves', len(leafset), 'certified', len(certified), 'to exact checker', len(unc))
sys.exit(1 if bad else 0)
