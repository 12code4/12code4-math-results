#!/usr/bin/env python3
"""Soundness test of the ask game (C++ binary, mode T = 0: least winning T) against the exact checker hbox
(lab code, src/g9g11/hbox9k_check_claude.c).  Soundness needs gameval >= exact max-window h for every set.
usage: validate_askgame_claude.py ASKGAME HBOX nsets seed Mmax [node_limit] [large]
Prints 'S gameval exact set' per decided set, 'T set' when the game hit its node limit (set skipped).
Sets: n in 3..9, max = M; half of them drawn from composites above M/4 (the regime of the two-band leftovers),
a quarter from prime-pair products s*p*q built on a few random primes (hub-rich), the rest uniform in [2, M).
"""
import sys, random, subprocess
ask, hbox, nsets, seed, Mmax = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
limit = sys.argv[6] if len(sys.argv) > 6 else '400000'
rng = random.Random(seed)
PR = [p for p in range(2, 200) if all(p % q for q in range(2, int(p ** .5) + 1))]
sets = []
while len(sets) < nsets:
    n = rng.randint(3, 9)
    M = rng.randint(max(n + 2, 12), Mmax)
    mode = rng.random() * (0.75 if len(sys.argv) > 7 and sys.argv[7] == 'large' else 1.0)   # 'large': only the first two kinds
    if mode < 0.5:
        pool = [x for x in range(M // 4, M) if any(x % p == 0 for p in PR if p * p <= x)]
    elif mode < 0.75:
        ps = rng.sample([p for p in PR if 3 <= p and p * p <= M], min(rng.randint(3, 5), len([p for p in PR if 3 <= p and p * p <= M]))) if M >= 25 else []
        pool = sorted({s * p * q for p in ps for q in ps for s in range(1, 10) if s * p * q < M and 6 * s * p * q > M})
    else:
        pool = list(range(2, M))
    if len(pool) < n - 1: continue
    sets.append(sorted(rng.sample(pool, n - 1) + [M]))
def exact(A):
    for T in range(max(1, len(A) // 2), 2 * len(A) + 1):
        out = subprocess.run([hbox, str(T)], input=' '.join(map(str, A)) + '\n', capture_output=True, text=True).stdout
        if ' OK ' in out: return T
        assert 'FAIL' in out, out
    raise RuntimeError
bad = nto = 0; gap = {}
for A in sets:
    out = subprocess.run([ask, '0', limit], input=' '.join(map(str, A)) + '\n', capture_output=True, text=True).stdout.split('\n')[0].split()
    if out[0] != 'V': nto += 1; print('T', *A, flush=True); continue
    gv = int(out[1]); ex = exact(A)
    if gv < ex:
        bad += 1; print('UNSOUND', A, gv, ex, flush=True)
    gap[gv - ex] = gap.get(gv - ex, 0) + 1
    print('S', gv, ex, *A, flush=True)
print(f'# sets={len(sets)} seed={seed} Mmax={Mmax} node_limit={limit} unsound={bad} game_timeouts={nto} gap(game-exact) histogram={sorted(gap.items())}')
