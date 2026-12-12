# Referee (Claude, 2026-12-05), band050 item 3, part A: own enumeration of the GS-feasible strip points
# (n^2/2 <= M < 0.55 n^2, i.e. 2M >= n^2 and 20M < 11 n^2; feasible: M in GS(M; 2n-2), Def. W' of the paper, no Lemma GS
# filter) for every n in [nlo, nhi], compared line by line with work050.tsv and the thresholds of thr050.tsv.
# Own code; imports nothing from the project.  usage: feas050.py work050.tsv thr050.tsv nlo nhi
import sys
KEYS = ['X6', 'XV', 'D1', 'D2c', 'D2n', 'CNT']      # bits 1, 2, 4, 8, 16, 32 (cert.c order)
work, thr = sys.argv[1], sys.argv[2]; nlo, nhi = int(sys.argv[3]), int(sys.argv[4])
NMAX = (11 * nhi * nhi) // 20 + 5
spf = list(range(NMAX + 1))
for i in range(2, int(NMAX ** 0.5) + 1):
    if spf[i] == i:
        for j in range(i * i, NMAX + 1, i):
            if spf[j] == j: spf[j] = i
def fac(d):
    f = {}
    while d > 1:
        p = spf[d]; f[p] = f.get(p, 0) + 1; d //= p
    return f
def Om(d): return sum(fac(d).values()) if d > 1 else 0
def divs(f):
    ds = [1]
    for p, k in f.items(): ds = [x * p ** j for x in ds for j in range(k + 1)]
    return ds
def in_gs_self(M, r):
    """M in GS(M; r): M not W'-packable at (r, 2) w.r.t. window length M."""
    f = fac(M)
    for x in divs(f):
        y = M // x
        comps = sorted([z for z in (x, y) if z > 1 and Om(z) >= 2], reverse=True)
        if all(M // q >= r + i for i, q in enumerate(comps, 1)): return False
    return True
L = {}
for ln in open(work):
    n, M, m = map(int, ln.split())
    if nlo <= n <= nhi: L.setdefault(n, {})[M] = m
T = {}
for ln in open(thr):
    if ln.startswith('#'): continue
    f = ln.rstrip('\n').split('\t'); n = int(f[0])
    if nlo <= n <= nhi: T[n] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]), list(map(int, f[5].split())), f[6])
bad = 0; tot_feas = tot_list = extra = 0
for n in range(nlo, nhi + 1):
    r = 2 * n - 2
    Mlo = -((-n * n) // 2); Mhi = (11 * n * n - 1) // 20
    assert 2 * Mlo >= n * n and 2 * (Mlo - 1) < n * n and 20 * Mhi < 11 * n * n and 20 * (Mhi + 1) >= 11 * n * n
    feas = [M for M in range(Mlo, Mhi + 1) if in_gs_self(M, r)]
    lst = L.get(n, {}); th = T[n][4]
    if (T[n][0], T[n][1], T[n][2]) != (Mlo, Mhi, len(feas)):
        bad += 1; print('THR-HEADER MISMATCH n=%d thr=%s own=(%d,%d,%d)' % (n, T[n][:3], Mlo, Mhi, len(feas)))
    fs = set(feas)
    for M in lst:
        if M not in fs: extra += 1; print('EXTRA (listed, not feasible by own code; harmless) n=%d M=%d' % (n, M))
        if not (Mlo <= M <= Mhi): bad += 1; print('OUTSIDE STRIP n=%d M=%d' % (n, M))
    for M in feas:
        exp = sum(1 << i for i in range(6) if M < th[i])
        got = lst.get(M, 0)
        if exp != got:
            bad += 1
            kind = 'MISSING/WRONGLY CLOSED' if exp & ~got else 'over-listed (harmless)'
            print('MASK MISMATCH n=%d M=%d expected %d listed %d  [%s]' % (n, M, exp, got, kind))
    tot_feas += len(feas); tot_list += len(lst)
print('n in [%d, %d]: own feasible %d, listed %d, extra %d, mismatches %d' % (nlo, nhi, tot_feas, tot_list, extra, bad))
