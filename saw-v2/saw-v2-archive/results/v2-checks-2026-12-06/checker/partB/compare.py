#!/usr/bin/env python3
"""Run auto_c_orig (orig) and auto_lean (lean) single-threaded on small cases and compare.
orig's first optional argument after POLICY is a dump-file name, so it is given "-".
Claims per case: (1) bound + 1e-10 (rounded to 1e-10)  -> should be CERTIFIED;
(2) bound - 1e-9 -> must be NOT CERTIFIED; (3) the exact max ratio bn/bd -> CERTIFIED;
(4) bn/bd minus 1/(1000 bd) -> must be NOT CERTIFIED with the same x? (it may or may not
certify after refinement of y; both programs must agree).
Binaries are expected in /tmp/pb (built with gcc -O2 [-fopenmp] ... -lm).
"""
import subprocess, re, os, sys
from fractions import Fraction
from decimal import Decimal

B = '/tmp/pb'
env = dict(os.environ, OMP_NUM_THREADS='1')
CASES = [s.split() for s in sys.argv[1:]] or [
    'zd 3 12 3', 'tri 12 3', 'zd 4 10 3', 'zd 3 14 0', 'zd 3 12 0', 'tri 12 0',
    'zd 3 10 3', 'zd 5 8 3', 'zd 6 7 3', 'zd 2 16 3', 'tri 14 3']
CASES = [c.split() if isinstance(c, str) else c for c in CASES]


def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=1800)
    return r.returncode, r.stdout + r.stderr


def norm(s):
    out = []
    for l in s.splitlines():
        if re.match(r'^(mine|lean) lattice|^cpu |^wall ', l):
            continue
        out.append(re.sub(r'  \[\d+s\]$', '', l))
    return out


allok = True
for c in CASES:
    rc, o = run([B + '/orig'] + c + ['-'])
    m = re.search(r'certified mu <= (\d+)/(\d+) = ([\d.]+)', o)
    bn, bd, dec = int(m.group(1)), int(m.group(2)), Decimal(m.group(3))
    hi = f'{int((dec + Decimal("1e-10")) * 10**10)}/{10**10}'
    lo = f'{int((dec - Decimal("1e-9")) * 10**10)}/{10**10}'
    ex = f'{bn}/{bd}'
    ex2 = f'{bn * 1000 - 1}/{bd * 1000}'
    claims = [hi, lo, ex, ex2]
    rco, o = run([B + '/orig'] + c + ['-'] + claims)
    rcl, l = run([B + '/lean'] + c + claims)
    hdr_o = [x for x in o.splitlines() if re.match('mine lattice', x)]
    hdr_l = [x for x in l.splitlines() if re.match('lean lattice', x)]
    same = norm(o) == norm(l) and rco == rcl == 0
    hdr_same = [h.split()[2:10] for h in hdr_o] == [h.split()[2:10] for h in hdr_l]
    allok &= same and hdr_same
    print(f'=== {" ".join(c)}: {hdr_l[0].split(" build")[0] if hdr_l else "?"}')
    for x in l.splitlines():
        if x.startswith(('certified', 'claim', 'reachable')):
            print('   ', x)
    print(f'    exit codes orig {rco} lean {rcl}; outputs identical apart from header name/timing: {same}; header fields identical: {hdr_same}')
    if not same:
        import difflib
        for d in difflib.unified_diff(norm(o), norm(l), lineterm='', n=0):
            print('      ', d)
    # sanity: the "lo" claim must fail in both
    if 'CERTIFIED (exact' in [x for x in l.splitlines() if x.startswith(f'claim {lo}')][0]:
        print('    !!! claim below the bound was CERTIFIED'); allok = False
print('ALL CASES IDENTICAL' if allok else 'SOME DIFFERENCE')
