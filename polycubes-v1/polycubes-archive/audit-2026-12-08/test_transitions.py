"""Audit: link test. The verifier's incremental transitions (+ state filter) must give, for any
family, exactly the allowed sets of grammar.family_allowed (the semantics also checked on
BFS trees by brute.py).  usage: python3 test_transitions.py CERT RULE ntrials"""
import sys, random
src = open(__file__.replace('test_transitions.py', 'wincert.py')).read()
src = src[:src.index('# ---------- 1. root types')]
cert, rule, ntr = sys.argv[1], sys.argv[2], int(sys.argv[3])
sys.argv = ['wincert.py', cert, rule]
g = {'__file__': __file__.replace('test_transitions.py', 'wincert.py'), '__name__': 'wt'}
exec(compile(src, 'wincert-head', 'exec'), g)
G = g['G']; D = g['D']; d = g['d']; FULL = g['FULL']
random.seed(2026)
bad = 0
for trial in range(ntr):
    Kl = sorted(random.sample(range(2 * d), random.randint(1, 2 * d)))
    KC = {}
    for y in Kl:
        cand = [t for t in range(2 * d) if t != (y ^ 1)]
        KC[y] = sorted(random.sample(cand, random.randint(0, len(cand))))
    ref = G.family_allowed(D, rule, Kl, KC)
    st = frozenset()
    Klt = tuple(Kl)
    for pos, y in enumerate(Kl):
        want = sum(1 << t for t in KC[y])
        hit = [(ck, add) for ck, add in g['transitions'](Klt, pos, FULL, st) if ck[0] == want]
        assert len(hit) == 1
        ck, added = hit[0]
        for t, m in zip(KC[y], ck[1]):
            if ref[(y, t)] != m: bad += 1
        st = g['filt'](Klt, pos, st | added)
print(f"{cert.split('/')[-1]} rule={rule}: {ntr} random families, mismatches between verifier transitions and family_allowed: {bad}")
