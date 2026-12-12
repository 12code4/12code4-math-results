"""Merge per-start-class bridges_per --cert outputs into one certificate file (round 2, Claude).

Keeps one XC line (all inputs must agree), every CERT/LOW line, and the '# bridges_per:' and
'# rounding self-test' header lines of each input.  Refuses duplicate (i, W, j) keys.
2026-11-27 (machine 3, referee fixes F3 and C5 of notes/review-lean2-arch-m3-2026-11-claude.md):
  - the first input's '# bridges_per:' line is also kept unprefixed, so that `bridges_per_post.py --cert-out`
    copies it into the _cert.txt file (lattice file, height, offsets, sweep); the inputs' header lines must
    agree apart from the fields starts= and threads=;
  - explicit checks instead of assert (not stripped by python -O).
Usage: python3 merge_certs.py OUT IN1 [IN2 ...]
"""
import sys


def check(cond, info):
    if not cond:
        raise SystemExit(f'merge_certs: check failed: {info!r}')


def geometry(line):
    """the '# bridges_per:' line without the fields that differ between start classes."""
    return ' '.join(f for f in line.split() if not f.startswith(('starts=', 'threads=')))


out, ins = sys.argv[1], sys.argv[2:]
check(len(ins) >= 1, 'no inputs')
xc, keys, body, hdr, bp = None, set(), [], [], None
nbps, starts = [], []
for fn in ins:
    nbp = 0
    for line in open(fn):
        t = line.split()
        if not t:
            continue
        if t[0] == 'XC':
            check(xc is None or xc == line, ('inputs at different x', fn))
            xc = line
        elif t[0] in ('CERT', 'LOW'):
            k = (t[0], int(t[1]), int(t[2]), int(t[3]))
            check(k[1:] not in keys, ('duplicate', k))
            keys.add(k[1:])
            body.append(line)
        elif line.startswith('# bridges_per:') or line.startswith('# rounding self-test') or line.startswith('## '):
            if line.startswith('# bridges_per:'):
                nbp += 1
                if bp is None:
                    bp = line
                starts += [f[len('starts='):] for f in line.split() if f.startswith('starts=')]
                check(geometry(line) == geometry(bp), ('inputs of different lattice/height/offsets/sweep', fn))
            hdr.append(f'# [{fn.split("/")[-1]}] ' + line.lstrip('# '))
    check(nbp <= 1, ('input with more than one # bridges_per: line', fn, nbp))
    nbps.append(nbp)
check(xc is not None, 'no XC line')
if bp is not None:   # C8, C9 (referee round 2): one header per input once any has one; starts= is the union
    check(all(k == 1 for k in nbps), ('an input has no # bridges_per: line', [i for i, k in zip(ins, nbps) if k != 1]))
    st = sorted({int(z) for s_ in starts for z in s_.split(',') if z.strip().isdigit()})
    bp = ' '.join(('starts=' + ','.join(map(str, st))) if f.startswith('starts=') else f for f in bp.split()) + '\n'
if bp is None:
    print('merge_certs: warning: no input has a # bridges_per: line; the certificate will not name its lattice', file=sys.stderr)
with open(out, 'w') as f:
    f.write('# merged by src/round2_claude/merge_certs.py from: ' + ' '.join(i.split('/')[-1] for i in ins) + '\n')
    if bp is not None:
        f.write(bp)
    f.writelines(hdr)
    f.write(xc)
    f.writelines(body)
print(f'{out}: {len(body)} CERT/LOW lines')
