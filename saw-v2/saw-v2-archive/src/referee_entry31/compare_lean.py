"""Referee of Entry 31 (Claude, 2026-11-26): exact rational comparison of lean_harness output.
For every (i, W, j): with U = Phi + chi*theta/(1-theta) (certified upper end of the two-sided pass) check
  LEANLOW <= U  (soundness of the lean pass as a lower bound), TMLOW <= U, and report
  |LEANLOW - TMLOW| / TMLOW and (LEANLOW - Plo) / Plo  (both must be rounding-sized if the matrices agree).
Also: the STRUCT / FINGERPRINT / SERIES verdicts; the SER lines against an independent DFS count
(indep_dfs.c) for n <= its NMAX; and optionally the harness CERT lines against production files at the
same x (byte identity).
Usage: python3 compare_lean.py HARNESS_OUT [...] [--dfs DFSFILE] [--prod PRODFILE ...]
"""
import sys
from fractions import Fraction as Q


def hx(s):
    return Q(float.fromhex(s))


args = sys.argv[1:]
dfs, prod, files = [], [], []
k = 0
while k < len(args):
    if args[k] == '--dfs':
        dfs.append(args[k + 1]); k += 2
    elif args[k] == '--prod':
        prod.append(args[k + 1]); k += 2
    else:
        files.append(args[k]); k += 1
cert, tml, lel, ser, raw, xs = {}, {}, {}, {}, {}, set()
verd = {'STRUCT': [0, 0], 'FINGERPRINT': [0, 0], 'SERIES': [0, 0]}
for fn in files:
    for line in open(fn):
        t = line.split()
        if not t:
            continue
        if t[0] == 'XC':
            xs.add(t[1])
        elif t[0] == 'CERT':
            key = tuple(map(int, t[1:4])); cert[key] = tuple(hx(z) for z in t[4:8]); raw[key] = line.strip()
        elif t[0] == 'TMLOW':
            tml[tuple(map(int, t[1:4]))] = (hx(t[4]), int(t[5]))
        elif t[0] == 'LEANLOW':
            lel[tuple(map(int, t[1:4]))] = (hx(t[4]), int(t[5]))
        elif t[0] == 'SER':
            ser[tuple(map(int, t[1:4]))] = list(map(int, t[4:]))
        elif t[0] in verd:
            verd[t[0]][0] += 1
            verd[t[0]][1] += t[-1] != 'ok'
assert len(xs) == 1, xs
print(f'x = {xs.pop()};  {len(cert)} keys')
for v, (n, b) in verd.items():
    print(f'  {v:12s}: {n} spans checked, {b} BAD')
viol = viol_tm = 0
dmax = Q(0); amax = Q(-1); amin = Q(1); rowsdiff = 0
for key in sorted(cert):
    plo, phi, chi, th = cert[key]
    U = phi + chi * th / (1 - th)
    lv, lr = lel[key]
    tv, tr = tml[key]
    viol += lv > U
    viol_tm += tv > U
    if tv > 0:
        d = abs(lv - tv) / tv
        dmax = max(dmax, d)
    if plo > 0:
        a = (lv - plo) / plo
        amax, amin = max(amax, a), min(amin, a)
    rowsdiff += lr != tr
print(f'  LEANLOW <= certified upper end: {len(cert) - viol}/{len(cert)} (violations {viol}); TMLOW <= upper end: violations {viol_tm}')
print(f'  max |LEANLOW - TMLOW| / TMLOW = {float(dmax):.3e};  rows differ in {rowsdiff} keys')
print(f'  (LEANLOW - Plo)/Plo in [{float(amin):.3e}, {float(amax):.3e}]')
for d in dfs:
    ref = {}
    for line in open(d):
        t = line.split()
        if t and t[0] == 'SER':
            ref[tuple(map(int, t[1:4]))] = list(map(int, t[4:]))
    nmax = len(next(iter(ref.values()))) - 1
    Wd = max(W for (_, W, _) in ref)
    mism, cmp_ = 0, 0
    keys = {k for k in set(ref) | set(ser) if k[1] <= Wd and any(kk[1] == k[1] and kk[0] == k[0] for kk in ser)}
    for key in sorted(keys):
        a = ser.get(key, [0] * 200)[:nmax + 1]
        b = ref.get(key, [0] * (nmax + 1))
        a = a + [0] * (nmax + 1 - len(a))
        cmp_ += 1
        if a != b:
            mism += 1
            print('   SER mismatch', key, a[:12], b[:12])
    print(f'  SER (lean tables) vs independent DFS {d.split("/")[-1]} (n <= {nmax}): {cmp_} keys, {mism} mismatches')
for p in prod:
    lines = {}
    for line in open(p):
        t = line.split()
        if t and t[0] == 'CERT':
            lines[tuple(map(int, t[1:4]))] = line.strip()
    common = [k for k in lines if k in raw]
    same = sum(lines[k] == raw[k] for k in common)
    print(f'  CERT lines vs {p.split("/")[-1]}: {same}/{len(common)} byte-identical')
