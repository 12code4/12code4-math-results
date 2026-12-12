"""Own F4 load-provenance check (referee of the bper6 phase-2 certificates, 2026-11-27).

For every run file (a start file: '## <time> start ...: <bper command>' header, then the run's output) in DIR:
  - the lattice file, height and sweep are read from the run's '# bridges_per:' line, the start class from its
    command (--starts), the binary from the command;
  - every '# leanload PATH (checksum C verified ...)' and '# leansave PATH (checksum C)' line is taken with the
    class and span parsed from PATH (lean_i<c>_W<W>.bin), and checked against the run's own start class;
  - a save is accepted as a source only if the same run built that span itself: its '# lean i=c W=w ...' (top span)
    or '# lean2 i=c W=w ...' line shows 'closed=1'/'dropped_moves=0' (top span) and the run did not load that
    span (no '# leanload'/'lean2load' line for it);
  - each load must match a save with the same lattice file, height, sweep, class, span and checksum, written
    before the load's run started.
Reports every load, and with --only PATTERN restricts the detailed listing to run files matching PATTERN.
Usage: python3 provenance.py DIR [--only 3-4-6-4_W28]
"""
import glob
import os
import re
import sys

PATH_RE = re.compile(r'lean_i(\d+)_W(\d+)\.bin')


def runs_of(fn):
    """A start file can hold several runs (appended); split on '## ... start' headers."""
    runs, cur = [], None
    for line in open(fn, encoding='utf-8', errors='replace'):
        if line.startswith('## ') and ' start ' in line:
            cur = {'file': os.path.basename(fn), 'time': line.split()[1], 'cmd': line.split('):', 1)[-1].strip(),
                   'hdr': None, 'loads': [], 'saves': [], 'built_top': {}, 'rc': None}
            runs.append(cur)
            continue
        if cur is None:
            continue
        if line.startswith('# bridges_per:') and cur['hdr'] is None:
            t = line.split()
            cur['hdr'] = (t[2], [z for z in t if z.startswith('h=')][0], [z for z in t if z.startswith('s=')][0],
                          [z for z in t if z.startswith('off=')][0])
        elif line.startswith('# leanload') or line.startswith('# lean2load'):
            m = PATH_RE.search(line)
            ck = re.search(r'checksum ([0-9a-f]+) verified', line)
            cur['loads'].append((int(m.group(1)), int(m.group(2)), ck.group(1) if ck else None, line.strip()))
        elif line.startswith('# leansave'):
            m = PATH_RE.search(line)
            ck = re.search(r'checksum ([0-9a-f]+)', line)
            cur['saves'].append((int(m.group(1)), int(m.group(2)), ck.group(1), line.strip()))
        elif line.startswith('# lean i='):
            m = re.search(r'i=(\d+) W=(\d+)', line)
            cur['built_top'][(int(m.group(1)), int(m.group(2)))] = ('closed=1' in line and 'dropped_moves=0' in line, line.strip())
        elif line.startswith('## rtime'):
            m = re.search(r'rc=(\d+)', line)
            cur['rc'] = int(m.group(1)) if m else None
    return runs


def starts_of(cmd):
    m = re.search(r'--starts (\S+)', cmd)
    return {int(z) for z in m.group(1).split(',')} if m else None


def main():
    d = sys.argv[1]
    only = sys.argv[sys.argv.index('--only') + 1] if '--only' in sys.argv else None
    runs = []
    for fn in sorted(glob.glob(os.path.join(d, '*.txt'))):
        runs += runs_of(fn)
    saves = {}
    bad = 0
    for r in runs:
        st = starts_of(r['cmd'])
        for (c, W, ck, line) in r['saves']:
            loaded_here = any(lc == c and lW == W for (lc, lW, _, _) in r['loads'])
            built = r['built_top'].get((c, W))
            ok = (st is not None and c in st and not loaded_here and built is not None and built[0]
                  and r['rc'] == 0 and r['hdr'] is not None)
            if ok:
                saves.setdefault((r['hdr'], c, W, ck), []).append(r)
            else:
                print(f'SAVE-NOT-SOURCE {r["file"]} {r["time"]}: {line} (built={built}, rc={r["rc"]})')
    nload = 0
    for r in runs:
        st = starts_of(r['cmd'])
        for (c, W, ck, line) in r['loads']:
            nload += 1
            src = [s for s in saves.get((r['hdr'], c, W, ck), []) if s['time'] < r['time']]
            ok = ck is not None and src and st is not None and c in st and r['rc'] == 0
            if not ok:
                bad += 1
            if not ok or only is None or only in r['file']:
                srcs = ', '.join(f'{s["file"]}@{s["time"]}' for s in src) or 'NONE'
                print(f'{"OK " if ok else "BAD"} {r["file"]} class {c} W {W} checksum {ck} lattice {os.path.basename(r["hdr"][0])} '
                      f'<- {srcs}')
    print(f'PROVENANCE {"OK" if bad == 0 else "FAIL"}: {nload} loads in {len(runs)} runs, {bad} without a matching '
          f'earlier save of a self-built table (same lattice file, height, sweep, offsets, class, span, checksum)')


if __name__ == '__main__':
    main()
