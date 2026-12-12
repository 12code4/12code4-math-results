"""Checks for the triangular beam port (notes/tri-beam-2026-11-claude.md); reads results/tri_beam/.

  python tri_beam_check.py exact      # beam off: --bounds 10, --run 11, --run 12 vs the committed Actions log
  python tri_beam_check.py exact13    # spans 2..12 at the L = 13 x_c and the exact LOW of span 13 vs the log
  python tri_beam_check.py beamval    # beam <= exact (exact rationals) for L = 3..12, K = 0 vs exact, threads

"Identical" means: the whitespace-separated fields before '#' of every XC / CERT / LOW / CSUM / BOUND line
(and S, mid, nnz, invalid of STRUCT) are equal as strings, i.e. the hex floats are byte-identical.
"""
import os
import subprocess
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'results')
OUT = os.path.join(RES, 'tri_beam')
LOG = os.path.join(RES, 'bridges_tri_run38782852774.txt')
TAGS = ('XC', 'CERT', 'LOW', 'CSUM', 'BOUND', 'STRUCT', 'CERTIFIED')


def key(line):
    w = line.split('#')[0].split()
    if not w or w[0] not in TAGS:
        return None
    if w[0] == 'STRUCT':
        kv = dict(t.split('=') for t in w[2:] if '=' in t)
        return ('STRUCT', w[1], kv['S'], kv['mid'], kv['nnz'], kv['invalid'])
    if w[0] == 'BOUND':
        return tuple(w[:3])                   # BOUND L mu>=... (timing after it)
    if w[0] == 'CERTIFIED':
        return tuple(w[:5])
    if w[0] == 'CSUM':
        return tuple(w[:4])                   # CSUM L sumAlo=... ok=...
    return tuple(w)


def lines(path, start=None, stop=None):
    """keys of the tagged lines of path; with start/stop: only the block from the first line containing
    `start` to the next line containing `stop`"""
    out, on = [], start is None
    with open(path, encoding='utf-8', errors='replace') as fh:
        for ln in fh:
            if not on and start in ln:
                on = True
            if on:
                k = key(ln)
                if k:
                    out.append(k)
                if stop is not None and stop in ln and (start is None or start not in ln):
                    break
    return out


def same(name, a, b):
    ok = a == b and len(a) > 0
    print(f"{name}: {len(a)} lines vs {len(b)} lines: {'IDENTICAL' if ok else 'DIFFERENT'}")
    if not ok:
        for x, y in zip(a, b):
            if x != y:
                print('   first difference:\n    ', x, '\n    ', y)
                break
    return ok


def check_exact():
    ok = True
    # the code change: pre-port binary vs ported binary, both 1 thread
    ok &= same('--bounds 10, 1 thread: pre-port bridges_tri.c (dccfd29) vs ported',
               lines(os.path.join(OUT, 'exact_bounds10_t1.txt'), start='XC 1 0x', stop='BOUND 10 '),
               lines(os.path.join(OUT, 'orig_bounds10_t1.txt'), start='XC 1 0x', stop='BOUND 10 '))
    # --bounds 10 block of the log: from 'XC 1 ' up to the BOUND 10 line
    ref = lines(LOG, start='XC 1 0x', stop='BOUND 10 ')
    new = lines(os.path.join(OUT, 'exact_bounds10.txt'), start='XC 1 0x', stop='BOUND 10 ')
    ok &= same('--bounds 10 (all spans, all L <= 10)', new, ref)
    for L, pred in ((11, '4.115330000'), (12, '4.118990000')):
        ref = [k for k in lines(LOG, start=f'(1/x0={pred})', stop='DONE total') if k[0] != 'STRUCT']
        new = [k for k in lines(os.path.join(OUT, f'exact_run{L}.txt')) if k[0] != 'STRUCT']
        ok &= same(f'--run {L} (XC, LOW {L}, CERT {L} l<{L}, CSUM, CERTIFIED)', new, ref)
    return ok


def check_exact13():
    ok = True
    ref = {k[2]: k[3:] for k in lines(LOG, start='(1/x0=4.122040000)', stop='DONE total') if k[0] == 'CERT'}
    new = {k[2]: k[3:] for k in lines(os.path.join(OUT, 'exact13_cert12.txt')) if k[0] == 'CERT'}
    xr = [k for k in lines(LOG, start='(1/x0=4.122040000)', stop='DONE total') if k[0] == 'XC']
    xn = [k for k in lines(os.path.join(OUT, 'exact13_cert12.txt')) if k[0] == 'XC']
    ok &= xr[0][2] == xn[0][2]
    ok &= same('L = 13 certificate, spans 2..12 at x_c (CERT fields)', [new[l] for l in sorted(new)], [ref[l] for l in sorted(ref)])
    lr = [k for k in lines(LOG, start='(1/x0=4.122040000)', stop='DONE total') if k[0] == 'LOW']
    ln = [k for k in lines(os.path.join(OUT, 'exact13_low13.txt')) if k[0] == 'LOW']
    ok &= same('L = 13 certificate, LOW 13 13 (exact lower pass, beam off)', ln, lr)
    return ok


def check_beamval():
    from bridges_post import hx
    ok = True
    for L in range(3, 13):
        p = os.path.join(OUT, f'bcert_L{L}.txt')
        if not os.path.exists(p):
            print(f'L={L}: missing'); ok = False; continue
        r = subprocess.run([sys.executable, os.path.join(HERE, 'bridges_tri_post.py'), 'post', p], capture_output=True, text=True)
        beams = [ln for ln in r.stdout.splitlines() if 'BEAM K=' in ln]
        good = r.returncode == 0 and len(beams) >= (8 if L <= 11 else 6) and all('(exact): True' in ln for ln in beams)
        ok &= good
        print(f"L={L}: {len(beams)} beam passes, all B_L^beam <= B_L^hi in exact rationals: {good}")
        for ln in beams:
            print('   ' + ln.strip())
        # K = 0 with the exact row count vs the exact lower end
        cert = [ln.split('#')[0].split() for ln in open(p) if ln.startswith(f'CERT {L} {L} ')][0]
        lo, phi = hx(cert[3]), hx(cert[4])
        if L > 11:
            continue
        bp = [ln.split('#')[0].split() for ln in open(os.path.join(OUT, f'bpass0_L{L}.txt')) if ln.startswith('BEAMPASS')][0]
        b0 = hx(bp[3])
        rel = float(abs(b0 - lo) / lo)
        g2 = b0 <= phi and rel < 1e-14 and bp[4] == cert[7]
        ok &= g2
        print(f"   K=0, {bp[4]} rows (exact pass: {cert[7]}): B^beam={float(b0):.17g} vs exact lo {float(lo):.17g}: "
              f"rel diff {rel:.2e}, <= exact hi: {b0 <= phi}  -> {g2}")
    for L in (10, 11):
        vals = []
        for t in (1, 2, 3):
            p = os.path.join(OUT, f'threads_L{L}_t{t}.txt')
            vals.append([tuple(ln.split('#')[0].split()) for ln in open(p) if ln.startswith('BEAMPASS')])
        g = vals[0] == vals[1] == vals[2] and len(vals[0]) == 2
        ok &= g
        print(f"threads L={L}: BEAMPASS lines (K=0 and K=0.3 mid) with 1, 2, 3 threads byte-identical: {g}  {vals[0]}")
    return ok


if __name__ == '__main__':
    sys.path.insert(0, HERE)
    ok = {'exact': check_exact, 'exact13': check_exact13, 'beamval': check_beamval}[sys.argv[1]]()
    print('CHECK OK' if ok else 'CHECK FAILURE')
    sys.exit(0 if ok else 1)
