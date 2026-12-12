#!/usr/bin/env python3
"""Referee: helper run dirs vs the merged run050L dir, and SHA256SUMS.txt of the record.

1. For every helper dir run050L_<W> and every block with a .done there: its _o<k>.txt/.err/.rc must be byte-identical
   to the merged copy, except H5's n451_455 (a duplicate of S4's run in run050L_h436), which must agree with the
   merged copy in every field except the per-point time (field 5), and the merged copy must be byte-identical to h436's.
   Also: every merged block is either in exactly one helper dir (byte-identical) or is a container A block (no helper copy);
   reports which.
2. SHA256SUMS.txt in the record: every listed file's sha256 recomputed from the merged run dir; the list must cover all
   59 x 4 x 3 block files.
"""
import hashlib, os, re, sys

D = '/path/to/runs/pilot050'
RUN = D + '/run050L'
REC = '/path/to/erdos-708/results/hall_dec3/band050/run050L_n201_495/SHA256SUMS.txt'
bad = []
def rd(p): return open(p, 'rb').read()

merged_blocks = sorted(f[:-5] for f in os.listdir(RUN) if f.endswith('.done'))
owner = {t: [] for t in merged_blocks}
for W in sorted(x for x in os.listdir(D) if x.startswith('run050L_')):
    hd = os.path.join(D, W)
    for t in sorted(f[:-5] for f in os.listdir(hd) if f.endswith('.done')):
        dup = (W == 'run050L_H5' and t == 'n451_455')
        for o in range(4):
            for ext in ('txt', 'err', 'rc'):
                fn = '%s_o%d.%s' % (t, o, ext)
                a, b = rd(os.path.join(hd, fn)), rd(os.path.join(RUN, fn))
                if a == b: continue
                if dup and ext == 'txt':
                    la, lb = a.decode().splitlines(), b.decode().splitlines()
                    strip = lambda L: [x.split('\t')[:4] + x.split('\t')[5:] for x in L]
                    ta = [float(x.split('\t')[4]) for x in la]; tb = [float(x.split('\t')[4]) for x in lb]
                    if strip(la) == strip(lb):
                        print('H5 %s o%d: %d lines, all fields equal except time (H5 sum %.1f s, merged sum %.1f s)'
                              % (t, o, len(la), sum(ta), sum(tb)))
                        continue
                bad.append('%s %s differs from merged' % (W, fn))
        if not dup:
            owner.setdefault(t, []).append(W)
        else:
            owner.setdefault(t, [])
            print('H5 n451_455 treated as duplicate (not counted as owner)')
print('blocks with a helper copy:')
for t in merged_blocks:
    if owner[t]: print('  %s <- %s' % (t, ','.join(w.replace('run050L_', '') for w in owner[t])))
noh = [t for t in merged_blocks if not owner[t]]
print('blocks with no helper copy (container A, run in run050L itself):', noh[0] if noh else '', '..', noh[-1] if noh else '', len(noh))
for t in merged_blocks:
    if len(owner[t]) > 1: bad.append('%s in several helper dirs %s' % (t, owner[t]))

# SHA256SUMS
listed = {}
for ln in open(REC):
    h, fn = ln.split(None, 1); fn = fn.strip()
    listed[fn] = h
want = {'%s_o%d.%s' % (t, o, e) for t in merged_blocks for o in range(4) for e in ('txt', 'err', 'rc')}
if set(listed) != want: bad.append('SHA256SUMS lists %d files, expected %d; diff %s' % (len(listed), len(want), sorted(set(listed) ^ want)[:10]))
nm = 0
for fn, h in listed.items():
    if hashlib.sha256(rd(os.path.join(RUN, fn))).hexdigest() != h: bad.append('sha mismatch ' + fn); nm += 1
print('SHA256SUMS.txt: %d files listed, %d mismatches' % (len(listed), nm))
print('BAD', len(bad))
for x in bad: print('  ', x)
