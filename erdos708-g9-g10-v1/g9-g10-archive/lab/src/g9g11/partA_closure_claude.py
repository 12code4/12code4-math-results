#!/usr/bin/env python3
"""Part A closure ledger for g(9) <= 12, 539 <= M <= 9449 (Claude, 2026-12-14, table thread).

Reads the stage-1 leaf files and the stage-1.5 (Lemma P) / stage-1.6 (Lemma C) certificate files from the
branch extracts given on the command line (each a directory holding problems/erdos-708/results/g9-g11/...),
and writes, for every Part A value of M in the stage-1 manifest, one stage-1 run whose leaves are all
certified, followed by one certificate line per leaf.

Accepted certificates (the same tests as the referees' runners):
  P: an OK line of an out15/pc15 file whose header has verified=yes and (leafmatch=yes or reverified=284R)
     (Lemma P, refereed in Entry 284-R; every line re-checkable by verify_pairpack_claude.py);
  C: an OK line of an out16/pc16 file whose header has refereed=286R and lcv=yes (Lemma C, Entries 286-R..289-R),
     or a set of lemmaC-pooled-2026-12-14/left_after_orders.txt (certified under the named-types rule, Entry 289-R).
Stage-1 runs: R line with rc=0 and a leaf count equal to the number of L lines.
Usage: partA_closure_claude.py MANIFEST OUT BRANCHDIR...   (BRANCHDIR names are recorded as given)."""
import os, re, sys, glob, collections
REL = 'problems/erdos-708/results/g9-g11'
man_path, out_path, dirs = sys.argv[1], sys.argv[2], sys.argv[3:]
part = {}
for l in open(man_path):
    if l.startswith('#') or not l.strip(): continue
    t = l.split()
    for m in t[3:]: part[int(m)] = t[0][0]
cert = {}
def add(nums, line, src):
    s = tuple(sorted(map(int, nums)))
    if len(s) == 9 and len(set(s)) == 9:
        tag = line.split()[0]
        if s not in cert or (cert[s][0] != 'P' and tag == 'P'): cert[s] = (tag, line, src)
stage1 = collections.defaultdict(list)
for d in dirs:
    br = os.path.basename(d.rstrip('/'))
    base = f'{d}/{REL}/nf9-run'
    for sub in ['stage1/out', 'pc']:
        for f in sorted(glob.glob(f'{base}/{sub}/*.txt')):
            L = open(f).read().splitlines()
            if not L or not L[0].startswith('R '): continue
            m = re.match(r'R (\d+) rc=(-?\d+).*leaves=(\d+)', L[0])
            if not m or m.group(2) != '0': continue
            lv = [tuple(sorted(map(int, x.split()[2:]))) for x in L[1:] if x.startswith('L ')]
            if len(lv) != int(m.group(3)): continue
            stage1[int(m.group(1))].append((f'{br}:{os.path.relpath(f, d)}', L[0], lv))
    for sub in ['stage1/out15', 'pc15']:
        for f in sorted(glob.glob(f'{base}/{sub}/*.txt')):
            L = open(f).read().splitlines()
            if not L or 'verified=yes' not in L[0] or not ('leafmatch=yes' in L[0] or 'reverified=284R' in L[0]): continue
            for x in L[1:]:
                if x.startswith('OK '):
                    add(x.split('set:')[1].split(), 'P ' + x[3:], f'{br}:{os.path.relpath(f, d)}')
    for sub in ['stage1/out16', 'pc16']:
        for f in sorted(glob.glob(f'{base}/{sub}/*.txt')):
            L = open(f).read().splitlines()
            if not L or not L[0].startswith('C ') or 'lcv=yes' not in L[0] or 'refereed=286R' not in L[0]: continue
            for x in L[1:]:
                if x.startswith('OK '):
                    add(x.split('set:')[1].split(), 'C ' + x[3:], f'{br}:{os.path.relpath(f, d)}')
    lao = f'{d}/{REL}/lemmaC-pooled-2026-12-14/left_after_orders.txt'
    if os.path.exists(lao):
        for x in open(lao):
            nums = x.split()[2:] if x.startswith('L ') else []
            if len(nums) == 9: add(nums, 'C named-types(Entry 289/289-R) M=%s set: %s' % (x.split()[1], ' '.join(nums)), f'{br}:{os.path.relpath(lao, d)}')
cnt = collections.Counter(); open_M = []
with open(out_path, 'w') as o:
    o.write('# Part A closure, g(9) <= 12 for 539 <= M <= 9449 outside the two-band M >= 3000; written by partA_closure_claude.py\n')
    o.write('# per M: "M <M> stage1 <source> <R line>", then one line per leaf: "<P|C> <certificate> | from <source>"\n')
    for M in sorted(x for x in part if part[x] == 'A'):
        runs = [r for r in stage1.get(M, []) if all(s in cert for s in r[2])]
        if not runs: open_M.append(M); continue
        src, R, lv = min(runs, key=lambda r: (len(r[2]), r[0]))
        o.write(f'M {M} stage1 {src} {R}\n')
        for s in lv:
            tag, line, csrc = cert[s]; cnt[tag] += 1
            o.write(f'{line} | from {csrc}\n')
    o.write(f'# summary: Part A M={sum(1 for x in part if part[x]=="A")} closed={sum(1 for x in part if part[x]=="A")-len(open_M)} open={len(open_M)} leaves P={cnt["P"]} C={cnt["C"]}\n')
print('open', open_M[:20], 'count', len(open_M), dict(cnt))
