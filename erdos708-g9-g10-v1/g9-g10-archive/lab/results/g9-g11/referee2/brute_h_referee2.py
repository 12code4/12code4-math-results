"""Referee 2: exact max over ALL windows of h(A, I), |I| = M = max A, from the definition only.
For each prime p | prod A the vector (min(v_p(x+i), e_p))_{i=1..M} depends only on x mod p^{e_p}; by CRT
every combination of per-prime residues occurs for some x >= 0.  So max_x h = max over the product
of the per-prime sets of DISTINCT patterns (no dominance pruning, no capping below e_p) of the exact
min cover, computed over all 2^M subsets of the window.  Small M only (M <= 15).
Then runs both lab checkers (own builds) on each set: hexact 'max', 'dec max', 'dec max-1';
g7f_window2 '--max' (D-line mode), 'T=max', 'T=max-1'.  Prints a summary.
usage: python3 brute_h_referee2.py nsets seed Mmax nmin nmax [maxcombos [smoothness B]]"""
import sys, random, subprocess, itertools
import numpy as np
from collections import Counter
nsets, seed, Mmax, nmin, nmax = map(int, sys.argv[1:6])
CAP = int(sys.argv[6]) if len(sys.argv) > 6 else 4000
rng = random.Random(seed)
def fac(x):
    f = Counter(); p = 2
    while p * p <= x:
        while x % p == 0: f[p] += 1; x //= p
        p += 1
    if x > 1: f[x] += 1
    return f
def vp(t, p):
    v = 0
    while t % p == 0: t //= p; v += 1
    return v
def brute_max(A):
    M = max(A); e = Counter()
    for a in A: e.update(fac(a))
    ps = sorted(e)
    nsub = 1 << M
    pc = np.array([bin(s).count('1') for s in range(nsub)], dtype=np.int16)
    okp = []
    for p in ps:
        q = p ** e[p]
        pats = {tuple(min(vp(x + i, p), e[p]) for i in range(1, M + 1)) for x in range(q)}
        arrs = []
        for pat in pats:
            S = np.zeros(nsub, dtype=np.int32)
            for i, v in enumerate(pat):
                if v:
                    S[np.arange(nsub)[(np.arange(nsub) >> i) & 1 == 1]] += v
            arrs.append(S >= e[p])
        okp.append(arrs)
    ncombo = 1
    for o in okp: ncombo *= len(o)
    if ncombo > CAP: return None
    best = 0
    for combo in itertools.product(*okp):
        ok = combo[0].copy()
        for b in combo[1:]: ok &= b
        h = int(pc[ok].min())
        if h > best: best = h
    return best
def dline(A):
    e = Counter()
    for a in A: e.update(fac(a))
    return "D %d %s" % (max(A), " ".join("%d %d" % (p, e[p]) for p in sorted(e)))
def run(cmd, inp):
    return subprocess.run(cmd, input=inp, capture_output=True, text=True).stdout.strip()
sets = []
B = int(sys.argv[7]) if len(sys.argv) > 7 else 0      # 0: any integers; B: B-smooth elements only
smooth = lambda x: B == 0 or max(fac(x)) <= B
while len(sets) < nsets:
    M = rng.randint(4, Mmax); n = rng.randint(nmin, nmax)
    pool = [x for x in range(2, M) if smooth(x)]
    if not smooth(M) or len(pool) < n - 1: continue
    rest = rng.sample(pool, n - 1)
    sets.append(sorted(rest) + [M])
stats = Counter()
for A in sets:
    hb = brute_max(A)
    if hb is None: stats['skipped (too many window patterns)'] += 1; continue
    s = " ".join(map(str, A))
    hm = run(['/tmp/ref2_hex', 'max'], s + "\n")
    hmax = int(hm.split('MAX')[1].split()[0])
    hd_ok = run(['/tmp/ref2_hex', 'dec', str(hb)], s + "\n")
    hd_fail = run(['/tmp/ref2_hex', 'dec', str(hb - 1)], s + "\n")
    wm = run(['/tmp/ref2_w2', '0', '--max'], dline(A) + "\n")
    wmax = int(wm.split('max_hcap')[1].split()[0])
    w_ok = run(['/tmp/ref2_w2', str(hb)], dline(A) + "\n")
    w_fail = run(['/tmp/ref2_w2', str(hb - 1)], dline(A) + "\n")
    good = (hmax == hb and wmax == hb and ' OK' in hd_ok and 'FAIL' in hd_fail and ' OK ' in w_ok and 'FAIL' in w_fail)
    stats['sets'] += 1; stats['agree' if good else 'DISAGREE'] += 1; stats['h=%d' % hb] += 1
    if not good: print("DISAGREE", A, "brute", hb, "hexmax", hmax, "w2max", wmax, hd_ok, hd_fail, w_ok, w_fail)
print("seed %d Mmax %d n %d..%d:" % (seed, Mmax, nmin, nmax), dict(sorted(stats.items())))
