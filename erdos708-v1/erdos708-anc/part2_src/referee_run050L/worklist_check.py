#!/usr/bin/env python3
"""Referee check 4 (run050L): work050L against work050, the lever thresholds, and the n <= 200 cert2 run.

(a) work050L (hash-checked) is a subsequence of work050 (hash-checked) made of byte-identical lines;
    every work050 line not in work050L has mask exactly 32 and n >= 415; per n, the dropped lines are exactly the
    work050 lines with bit 32 and M >= thr(n), thr from lever050/cntlev_400_596.tsv (and nothing dropped where
    thr(n) = Mhi + 1, i.e. n = 400..414 open); work050L has no line with n >= 496 (max n reported).
(b) n <= 200: pilot050/n200/small200.tsv (hash-checked against its SHA256SUMS.txt) equals the work050 lines with
    n <= 200 (as a set, each once), n200_out.txt has exactly one line per small200 line with the same (n, M, mask),
    X = 0 and no FAILS on every line except (15,114) and (15,117).
(c) Threshold spot check: cntlev thresholds against the Entry 285 referee's m4 evaluations (m4_400_500.txt,
    m4_501_596.txt): for every n listed there with a PASS line, M0 must equal cntlev's threshold (or, for the
    'open' n = 400..414, cntlev's threshold must be Mhi + 1).
"""
import hashlib, re
D = '/path/to/runs'
W050, W050L = D + '/pilot050/work050.tsv', D + '/lever050/work050L.tsv'
CNT = '/path/to/erdos-708/results/hall_dec3/lever050/cntlev_400_596.tsv'
REF = '/path/to/erdos-708/results/hall_dec3/referee_lever050/'
bad = []
def sha(p): return hashlib.sha256(open(p, 'rb').read()).hexdigest()
for p, h in ((W050, '26786e2938dfdf236834bcc5ef13b2cb2aeb94f87d53f5ce5a8a4f662ea0b04b'),
             (W050L, '1a82c6903d44fa79ff4a98c7e32e4848d36de77535a7f21722390b7d41335756')):
    ok = sha(p) == h; print(p, 'sha256', 'OK' if ok else 'MISMATCH'); ok or bad.append('hash ' + p)
A = open(W050).read().splitlines(); L = open(W050L).read().splitlines()
thr = {}
for ln in open(CNT):
    f = ln.split('\t'); thr[int(f[0])] = int(f[1])
# (a) subsequence and dropped lines
i = 0; dropped = []
for ln in A:
    if i < len(L) and L[i] == ln: i += 1
    else: dropped.append(ln)
if i != len(L): bad.append('work050L is not a subsequence of work050 (matched %d of %d)' % (i, len(L)))
print('work050 %d lines, work050L %d lines, subsequence matched %d, dropped %d' % (len(A), len(L), i, len(dropped)))
dn = {}
for ln in dropped:
    n, M, m = map(int, ln.split())
    if m != 32 or n < 415: bad.append('dropped line with mask %d n %d' % (m, n))
    dn.setdefault(n, []).append(M)
for n in range(400, 597):
    Mlo = -((-n * n) // 2); Mhi = -((-11 * n * n) // 20) - 1
    t = thr[n]
    exp = sorted(int(x.split()[1]) for x in A if int(x.split()[0]) == n and (int(x.split()[2]) & 32) and int(x.split()[1]) >= t) if n in dn or t <= Mhi else []
    if sorted(dn.get(n, [])) != exp: bad.append('n=%d dropped set differs from M >= thr %d' % (n, t))
    if not (Mlo <= t <= Mhi + 1): bad.append('n=%d thr %d outside [Mlo, Mhi+1]' % (n, t))
    if n <= 414 and t != Mhi + 1: bad.append('n=%d expected open (thr = Mhi+1)' % n)
    if n >= 496 and t != Mlo: bad.append('n=%d expected thr = ceil(n^2/2)' % n)
kept_hi = [x for x in L if int(x.split()[0]) >= 400]
for x in kept_hi:
    n, M, m = map(int, x.split())
    if (m & 32) and M >= thr[n]: bad.append('kept line %s has M >= thr' % x)
mx = max(int(x.split()[0]) for x in L)
print('max n in work050L', mx, '; lines with n >= 496:', sum(1 for x in L if int(x.split()[0]) >= 496))
if mx >= 496: bad.append('work050L has n >= 496')
# (b) n <= 200
S = D + '/pilot050/n200/'
for ln in open(S + 'SHA256SUMS.txt'):
    h, fn = ln.split(); ok = sha(S + fn) == h
    print('n200/' + fn, 'sha256', 'OK' if ok else 'MISMATCH'); ok or bad.append('n200 hash ' + fn)
small = open(S + 'small200.tsv').read().splitlines()
w200 = [x for x in A if int(x.split()[0]) <= 200]
w200L = [x for x in L if int(x.split()[0]) <= 200]
print('work050 n<=200: %d, work050L n<=200: %d, small200: %d' % (len(w200), len(w200L), len(small)))
if sorted(small) != sorted(w200) or len(set(small)) != len(small): bad.append('small200 != work050 n<=200')
if w200L != w200: bad.append('work050L n<=200 != work050 n<=200')
outk = {}; nx = 0
for ln in open(S + 'n200_out.txt'):
    f = ln.rstrip('\n').split('\t'); k = '\t'.join(f[:3]); outk[k] = outk.get(k, 0) + 1
    X = int(re.search(r' X=(\d+) ', ln).group(1))
    exc = f[0] == '15' and f[1] in ('114', '117')
    if (X != 0 or 'FAILS' in ln) and not exc: bad.append('n200 X/FAILS at ' + k); nx += 1
    if exc: print('  exempt point', k, 'X=%d' % X)
if sorted(outk) != sorted(small) or any(v != 1 for v in outk.values()): bad.append('n200_out keys != small200')
print('n200_out: %d distinct keys, non-exempt X>0 or FAILS: %d' % (len(outk), nx))
# (c) thresholds vs Entry 285 referee
nchk = 0
for fn in ('m4_400_500.txt', 'm4_501_596.txt'):
    for ln in open(REF + fn):
        m = re.match(r'n=(\d+) M0=(\d+) .*: PASS', ln)
        if m:
            n, M0 = int(m.group(1)), int(m.group(2)); nchk += 1
            if thr[n] != M0: bad.append('n=%d cntlev %d vs referee M0 %d' % (n, thr[n], M0))
        m = re.match(r'n=(\d+) m4 open, threshold (\d+) = Mhi\+1: consistent', ln)
        if m:
            nchk += 1
            if thr[int(m.group(1))] != int(m.group(2)): bad.append('open n=%s mismatch' % m.group(1))
print('thresholds matched against Entry 285 referee lines:', nchk)
print('BAD', len(bad))
for x in bad[:40]: print('  ', x)
