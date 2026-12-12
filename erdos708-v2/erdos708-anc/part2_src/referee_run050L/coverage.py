#!/usr/bin/env python3
"""Referee coverage check of the run050L strip run (Entry 293), written independently of verify050Lg.sh.

For every block n<a>_<b> (a = 201, 206, ..., 491; b = a+4) and offset o in 0..3 the driver ran
    cert2g work050L.tsv 4 o a b
i.e. cert2g took the work-list lines with 0-based global line index k, k % 4 == o, and a <= n <= b, in file order.
This script checks, for the merged run dir:
  - the sha256 of work050L.tsv;
  - every expected (n, M, mask) sequence equals the output's (n, M, mask) sequence exactly (order included);
  - every output line parses strictly (fixed field set and order, integers, time a decimal, no NUL bytes),
    X = 0, no FAILS field;
  - .err empty, .rc == "0\\n", .done present; no output files for other blocks; no other n*_o* names;
  - union over blocks = every work050L line with 201 <= n <= 495, each exactly once;
  - totals (S, F, C, X, nodes/n^2 max, slowest, summed time) for comparison with the record.
Writes a parsed table (n M mask G small big Etot S F C X nodes hash time block o) to argv[2] if given.
"""
import hashlib, os, re, sys

RUN = '/path/to/runs/pilot050/run050L'
WL = '/path/to/runs/lever050/work050L.tsv'
WSHA = '1a82c6903d44fa79ff4a98c7e32e4848d36de77535a7f21722390b7d41335756'
LINE = re.compile(r'^(\d+)\t(\d+)\t(\d+)\tG=(\d+) small=(\d+) big=(\d+) Etot=(\d+) S=(\d+) F=(\d+) C=(\d+) X=(\d+) '
                  r'nodes=(\d+) hash=([0-9a-f]{16})\t(\d+\.\d{4})$')

def main():
    out = open(sys.argv[2], 'w') if len(sys.argv) > 2 else None
    run = sys.argv[1] if len(sys.argv) > 1 else RUN
    bad = []
    data = open(WL, 'rb').read()
    sha = hashlib.sha256(data).hexdigest()
    print('work050L sha256', sha, 'OK' if sha == WSHA else 'MISMATCH')
    if sha != WSHA: bad.append('work050L hash')
    wl = []
    for k, ln in enumerate(data.decode().splitlines()):
        p = ln.split('\t')
        assert len(p) == 3, ln
        wl.append((k, int(p[0]), int(p[1]), int(p[2])))
    print('work050L lines', len(wl))
    want_all = [(n, M, m) for (k, n, M, m) in wl if 201 <= n <= 495]
    blocks = [(a, a + 4) for a in range(201, 496, 5)]
    assert blocks[-1] == (491, 495)
    groups = {}
    for (k, n, M, m) in wl:
        if 201 <= n <= 495: groups.setdefault(((n - 201) // 5, k % 4), []).append((n, M, m))
    seen = {}
    tot = dict(S=0, F=0, C=0, X=0, pts=0, Cpos=0, t=0.0)
    maxr = (0, None); slow = (0.0, None)
    files_expected = set()
    for (a, b) in blocks:
        tag = 'n%d_%d' % (a, b)
        files_expected.add(tag + '.done')
        if not os.path.exists(os.path.join(run, tag + '.done')): bad.append(tag + ' no .done')
        for o in range(4):
            for ext in ('txt', 'err', 'rc'): files_expected.add('%s_o%d.%s' % (tag, o, ext))
            exp = groups.get(((a - 201) // 5, o), [])
            raw = open(os.path.join(run, '%s_o%d.txt' % (tag, o)), 'rb').read()
            if b'\0' in raw: bad.append('%s o%d NUL bytes' % (tag, o))
            if raw and not raw.endswith(b'\n'): bad.append('%s o%d no final newline' % (tag, o))
            got = []
            for ln in raw.decode().splitlines():
                mm = LINE.match(ln)
                if not mm:
                    bad.append('%s o%d unparsable/FAILS line: %r' % (tag, o, ln[:120])); continue
                f = mm.groups()
                n, M, mask = int(f[0]), int(f[1]), int(f[2])
                G, sm, bg, Et, S, F, C, X, nodes = map(int, f[3:12]); h = f[12]; t = float(f[13])
                got.append((n, M, mask))
                key = (n, M, mask)
                seen[key] = seen.get(key, 0) + 1
                if X != 0: bad.append('%s o%d X=%d at %s' % (tag, o, X, key))
                tot['S'] += S; tot['F'] += F; tot['C'] += C; tot['X'] += X; tot['pts'] += 1; tot['t'] += t
                if C > 0: tot['Cpos'] += 1
                r = nodes / (n * n)
                if r > maxr[0]: maxr = (r, key)
                if t > slow[0]: slow = (t, key)
                if out: out.write('\t'.join(map(str, (n, M, mask, G, sm, bg, Et, S, F, C, X, nodes, h, f[13], tag, o))) + '\n')
            if got != exp: bad.append('%s o%d key sequence differs (got %d, want %d)' % (tag, o, len(got), len(exp)))
            err = open(os.path.join(run, '%s_o%d.err' % (tag, o)), 'rb').read()
            if err: bad.append('%s o%d stderr nonempty' % (tag, o))
            rc = open(os.path.join(run, '%s_o%d.rc' % (tag, o)), 'rb').read()
            if rc != b'0\n': bad.append('%s o%d rc %r' % (tag, o, rc))
    # files present
    present = set(os.listdir(run))
    blockish = {f for f in present if re.match(r'^n\d+_\d+', f) and not f.endswith('.claim')}
    extra = sorted(blockish - files_expected); missing = sorted(files_expected - present)
    other = sorted(present - blockish - files_expected)
    if extra: bad.append('extra block files: %s' % extra[:20])
    if missing: bad.append('missing files: %s' % missing[:20])
    print('non-block files in run dir (not used by the check):', len(other), sorted({re.sub(r'\d+', '#', x) for x in other}))
    dup = [k for k, v in seen.items() if v != 1]
    if dup: bad.append('keys seen more than once: %d e.g. %s' % (len(dup), dup[:5]))
    if set(seen) != set(want_all) or len(want_all) != len(set(want_all)):
        bad.append('union of outputs != work050L lines with 201<=n<=495 (outputs %d distinct, list %d, list distinct %d)'
                   % (len(seen), len(want_all), len(set(want_all))))
    print('blocks', len(blocks), 'list lines 201..495', len(want_all), 'output lines', tot['pts'])
    print('totals S %d F %d C %d X %d; points with C>0 %d; max nodes/n^2 %.2f at %s; slowest %.4f s at %s; summed time %.0f s'
          % (tot['S'], tot['F'], tot['C'], tot['X'], tot['Cpos'], maxr[0], maxr[1], slow[0], slow[1], tot['t']))
    print('BAD', len(bad))
    for x in bad[:50]: print('  ', x)

main()
