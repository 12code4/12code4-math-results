#!/usr/bin/env python3
"""Referee round 2 (machine 3, 2026-11-27): every '# leanload' line of a start file must carry the checksum of a
'# leansave' line written by a start file of the same lattice, class and span.  Usage: leanload_provenance.py DIR"""
import glob, re, sys
D = sys.argv[1]
saves = {}
for f in glob.glob(f'{D}/*_start*.txt'):
    lat = f.split('/')[-1].split('_W')[0]
    for l in open(f):
        m = re.match(r'# leansave \S+/lean_i(\d+)_W(\d+)\.bin \(checksum (\w+)', l)
        if m: saves[m.group(3)] = (lat, m.group(1), m.group(2), f.split('/')[-1])
bad = n = 0
for f in sorted(glob.glob(f'{D}/*_start*.txt')):
    lat = f.split('/')[-1].split('_W')[0]
    for l in open(f):
        m = re.match(r'# leanload \S+/lean_i(\d+)_W(\d+)\.bin \(checksum (\w+)', l)
        if m:
            n += 1; s = saves.get(m.group(3))
            ok = s is not None and s[:3] == (lat, m.group(1), m.group(2))
            bad += not ok
            print(f.split('/')[-1], f'i={m.group(1)} W={m.group(2)} {m.group(3)}', '<-', s[3] if s else None, 'OK' if ok else 'NO MATCH')
print(f'{n} leanload lines, {bad} without a same-lattice/class/span leansave')
