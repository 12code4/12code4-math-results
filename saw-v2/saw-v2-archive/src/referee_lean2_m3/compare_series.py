#!/usr/bin/env python3
"""Compare BR (brute.c), LSER (lean tables) and SER (tm_build) series, and summarise STRUCT/RES lines (referee)."""
import sys
O, lat, cls = sys.argv[1], sys.argv[2], sys.argv[3].split()
def load(path, tag):
    d = {}
    for line in open(path):
        t = line.split()
        if t and t[0] == tag:
            d[(int(t[1]), int(t[2]), int(t[3]))] = [int(z) for z in t[4:]]
    return d
bad = keys = 0; sbad = rbad = nres = 0; Wmax = 0
for i in cls:
    br = load(f'{O}/{lat}_brute_i{i}.txt', 'BR')
    ls = load(f'{O}/{lat}_harness_i{i}.txt', 'LSER')
    se = load(f'{O}/{lat}_series_i{i}.txt', 'SER')
    for k in set(br) | set(ls) | set(se):
        keys += 1
        a, b, c = br.get(k), ls.get(k), se.get(k)
        if not (a == b == c):
            bad += 1
            print('MISMATCH', k, a, b, c)
        Wmax = max(Wmax, k[1])
    for line in open(f'{O}/{lat}_harness_i{i}.txt'):
        if line.startswith('STRUCT'):
            f = dict(z.split('=') for z in line.split()[1:])
            if f['closed'] != '1' or f['dropped'] != '0' or f['lean_states'] != f['tm_states'] or f['stage_mismatch'] != '0':
                sbad += 1; print('STRUCT BAD', line.strip())
        if line.startswith('RES'):
            nres += 1
            if 'bit_identical=1' not in line or 'certified=1/1' not in line:
                rbad += 1; print('RES BAD', line.strip())
print(f'{lat}: classes {cls}, W <= {Wmax}: {keys} nonzero (i,W,j) keys, series BR == LSER == SER: {keys - bad}/{keys}; '
      f'STRUCT mismatches {sbad}; lean_cert == eval_cert bit for bit: {nres - rbad}/{nres}')
