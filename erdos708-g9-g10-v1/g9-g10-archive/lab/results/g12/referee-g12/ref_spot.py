"""Referee (g12): spot-check both checkers against ref_brute on random small sets.
For each set with brute max h: hexact dec h -> OK, dec h-1 -> FAIL; g7f_window2 at T=h -> OK and
T=h-1 -> FAIL, both on the set line (n<=8) and on the demand (D) line.  Also hexact max == h."""
import random, subprocess, sys
from collections import Counter, defaultdict
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 12)
NS = int(sys.argv[2]) if len(sys.argv) > 2 else 300
def fac(x):
    f = Counter(); p = 2
    while p * p <= x:
        while x % p == 0: f[p] += 1; x //= p
        p += 1
    if x > 1: f[x] += 1
    return f
def period(A):
    e = Counter()
    for a in A: e.update(fac(a))
    P = 1
    for p, k in e.items(): P *= p ** k
    return P, e
smooth = [x for x in range(2, 41) if max(fac(x)) <= 7]
sets = set()
while len(sets) < NS:
    if random.random() < 0.6:
        M = random.randint(4, 18); n = random.randint(2, min(8, M - 1))
        A = sorted(random.sample(range(2, M), n - 1) + [M])
    else:
        M = random.choice([x for x in smooth if x >= 8]); cand = [x for x in smooth if x < M]
        n = random.randint(2, min(8, len(cand) + 1)); A = sorted(random.sample(cand, n - 1) + [M])
    if period(A)[0] <= 400000: sets.add(tuple(A))
sets = sorted(sets)
def run(cmd, inp):
    return subprocess.run(cmd, input=inp, capture_output=True, text=True).stdout.splitlines()
br = run(['./ref_brute'], "".join(" ".join(map(str, A)) + "\n" for A in sets))
H = {}
for A, l in zip(sets, br):
    assert l != 'SKIP'; H[A] = int(l.split()[0])
bad = 0; tests = Counter()
hm = run(['./hexact_ref', 'max'], "".join(" ".join(map(str, A)) + "\n" for A in sets))
for A, l in zip(sets, hm):
    v = int(l.split('MAX')[1].split()[0]); tests['hexact max'] += 1
    if v != H[A]: print("hexact max differs", A, v, H[A]); bad += 1
byT = defaultdict(list)
for A in sets: byT[H[A]].append(A)
for h, L in byT.items():
    for T, want in ((h, 'OK'), (h - 1, 'FAIL')):
        if T < 0: continue
        out = run(['./hexact_ref', 'dec', str(T)], "".join(" ".join(map(str, A)) + "\n" for A in L))
        for A, l in zip(L, out):
            tests['hexact dec'] += 1
            if want not in l.split() and not l.split()[len(A)] == want: print("hexact", A, T, l); bad += 1
        Ls = [A for A in L if len(A) <= 8]
        out = run(['./g7fw2_ref', str(T)], "".join("S " + " ".join(map(str, A)) + "\n" for A in Ls))
        for A, l in zip(Ls, out):
            tests['g7f S'] += 1
            if l.split()[len(A) + 1] != want: print("g7f S", A, T, l); bad += 1
        Dl = []
        for A in L:
            e = period(A)[1]
            Dl.append("D %d %s # %s\n" % (max(A), " ".join("%d %d" % (p, e[p]) for p in sorted(e)), " ".join(map(str, A))))
        out = run(['./g7fw2_ref', str(T)], "".join(Dl))
        for A, l in zip(L, out):
            tests['g7f D'] += 1
            if ((" OK " in l) != (want == 'OK')) or ((" FAIL " in l) != (want == 'FAIL')): print("g7f D", A, T, l); bad += 1
print("sets", len(sets), "h distribution", dict(sorted(Counter(H.values()).items())), "tests", dict(tests), "disagreements", bad)
