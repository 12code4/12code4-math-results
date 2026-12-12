#!/usr/bin/env python3
"""Final coverage check of the #708 n^2/2 bridge run (bridge050_OV, 903,178 cells, batches b000-b070).

Checks, from the committed output files only (not from summary lines):
  1. the 71 batch lists concatenate to bridge050_OV.tsv (sha256 in sizing/lists_SHA256SUMS.txt);
  2. each batch has exactly one output folder among cloud/ cloud2/ cloud3/ pc/;
  3. in that folder: every piece (4 for b000-b002, 16 after) has rc 0 and empty stderr, every output line has exactly
     5 tab fields in the cert2g format, the (n, M, type) keys equal the batch list as a multiset,
     and X = 0 on every line;
  4. every cell of the full list has exactly one output line over the whole run (exact cover);
  5. the folder's summary END line agrees (keys=equal, X_pos_lines=0, fails_lines=0, rcs=0, err_bytes=0),
     and the ledger of the machine that ran it has a 'done' line for the batch.
Also writes, per batch, the sha256 of its list and a content digest of its output (sorted lines with
the timing field removed), so a later resample can be compared against a fixed record.

Usage (from the repo root):  python3 problems/erdos-708/src/hall_dec3/bridge050/coverage_check.py OUTDIR
"""
import gzip, glob, hashlib, os, re, sys

R = 'part2_results/bridge050'
FULL_SHA = open(f'{R}/sizing/lists_SHA256SUMS.txt').read().split()[0]
LINE = re.compile(r'G=\d+ small=\d+ big=\d+ Etot=(\d+) S=\d+ F=\d+ C=\d+ X=(\d+) nodes=\d+ hash=[0-9a-f]{16}')
outdir = sys.argv[1]
os.makedirs(outdir, exist_ok=True)

h = hashlib.sha256(); lists = {}; full = []
for b in [f'b{i:03d}' for i in range(71)]:
    data = gzip.open(f'{R}/batches/{b}.tsv.gz', 'rb').read(); h.update(data)
    lists[b] = (data.decode().splitlines(), hashlib.sha256(data).hexdigest()); full += lists[b][0]
concat = h.hexdigest()
problems = []
if concat != FULL_SHA: problems.append(f'concatenated lists sha256 {concat} != {FULL_SHA}')
if len(set(full)) != len(full): problems.append('duplicate cells in the full list')

ledgers = {}
for d in ('cloud', 'cloud2', 'cloud3'):
    for line in open(f'{R}/{d}/ledger.tsv'):
        p = line.rstrip('\n').split('\t')
        if len(p) >= 2 and p[1] == 'done': ledgers.setdefault(p[0], set()).add(d)

seen = {}; rows = []; tot_s = 0.0; etot_pos = 0
for b, (L, lsha) in lists.items():
    dirs = [d for d in ('cloud', 'cloud2', 'cloud3', 'pc') if os.path.isdir(f'{R}/{d}/{b}')]
    if len(dirs) != 1:
        problems.append(f'{b}: output folders {dirs}'); continue
    d = dirs[0]; F = f'{R}/{d}/{b}'
    pieces = sorted(glob.glob(f'{F}/o*.txt.gz'))
    rcs = [open(r).read().strip() for r in glob.glob(f'{F}/o*.rc')]
    errb = sum(os.path.getsize(e) for e in glob.glob(f'{F}/o*.err'))
    keys = []; content = []; xpos = 0; bad = 0
    for fn in pieces:
        for line in gzip.open(fn, 'rt'):
            p = line.rstrip('\n').split('\t')
            m = LINE.fullmatch(p[3]) if len(p) == 5 else None
            if not m: bad += 1; continue
            if int(m.group(2)) > 0: xpos += 1
            if int(m.group(1)) > 0: etot_pos += 1
            keys.append('\t'.join(p[:3])); content.append('\t'.join(p[:4])); tot_s += float(p[4])
    summ = open(f'{F}/summary.txt').read()
    end = [l for l in summ.splitlines() if l.startswith(f'END {b} ')]
    end_ok = len(end) >= 1 and all(t in end[-1] for t in
             ('keys=equal', 'X_pos_lines=0', 'fails_lines=0', 'rcs=0', 'err_bytes=0'))
    bins = sorted(set(re.findall(r'bin=([0-9a-f]+)', summ)))
    ledger_ok = (d == 'pc') or (d in ledgers.get(b, set()))
    ok = (len(pieces) >= 1 and len(rcs) == len(pieces) and set(rcs) == {'0'} and errb == 0 and bad == 0
          and sorted(keys) == sorted(L) and xpos == 0 and end_ok and ledger_ok)
    if not ok: problems.append(f'{b}: check failed in {d}')
    digest = hashlib.sha256('\n'.join(sorted(content)).encode()).hexdigest()
    rows.append('\t'.join([b, d, str(len(L)), str(len(pieces)), L[0].split('\t')[0], L[-1].split('\t')[0], lsha, digest,
                           ','.join(bins), 'pass' if ok else 'FAIL']))
    for k in keys: seen[k] = seen.get(k, 0) + 1

exact = len(seen) == len(full) and set(seen) == set(full) and all(v == 1 for v in seen.values())
if not exact: problems.append('exact cover fails')
with open(f'{outdir}/coverage_by_batch.tsv', 'w') as f:
    f.write('# batch\tfolder\tcells\tpieces\tn_first\tn_last\tlist_sha256\toutput_digest_sha256(sorted lines, timing removed)\tbinary\tresult\n')
    f.write('\n'.join(rows) + '\n')
summary = [f'full list: {len(full)} cells, {len(set(full))} distinct, concatenated batch lists sha256 {concat} '
           f'({"matches" if concat == FULL_SHA else "DOES NOT match"} sizing/lists_SHA256SUMS.txt)',
           f'batches passing: {sum(r.endswith("pass") for r in rows)} of 71',
           f'cells with exactly one output line: {sum(1 for v in seen.values() if v == 1)} of {len(full)}; exact cover {exact}',
           f'lines with Etot > 0: {etot_pos}; summed per-cell time {round(tot_s)} s',
           'RESULT: ' + ('PASS' if not problems else 'FAIL: ' + '; '.join(problems))]
open(f'{outdir}/coverage_summary.txt', 'w').write('\n'.join(summary) + '\n')
print('\n'.join(summary))
