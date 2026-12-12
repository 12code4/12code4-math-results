#!/usr/bin/env python3
"""r47_listcheck_claude.py -- referee R47 of Entry 196 (Claude Opus 5.5 agent, 2026-11-28).  stdlib only.

Checks that the type lists types_c{c}.txt used by Entry 196's driver are complete and irredundant:
  * every line is a valid Gamma_2 type (k in 2..4, 7 distinct (slot, s) with i <= j < k, s in 1..6, exactly c
    elements with s >= 2, every label in >= 3 elements);
  * no two lines lie in the same S_k-orbit (own orbit key: the sorted tuple of the 7 permuted elements, minimised
    over S_k, computed here independently of largeM_types_claude.canon);
  * per (k, c) the number of lines equals the Burnside orbit count of r47_orbits_claude.c (passed on stdin).
Distinct orbits + equal count = every orbit appears exactly once.

Also writes the compact numeric form used by r47_typedp_claude.c: one line per type,
  "idx k i1 j1 s1 ... i7 j7 s7".

usage: r47_listcheck_claude.py TYPEDIR OUTDIR < orbits.txt
"""
import sys, os, ast, itertools, hashlib
from collections import Counter


def main():
    tdir, odir = sys.argv[1], sys.argv[2]
    orb = {}
    for line in sys.stdin:
        w = line.split()
        if w and w[0] == 'k':
            orb[(int(w[1]), int(w[3]))] = int(w[7])
    perms = {k: list(itertools.permutations(range(k))) for k in (2, 3, 4)}
    allok = True
    for c in range(8):
        fn = os.path.join(tdir, 'types_c%d.txt' % c)
        seen = set()
        cnt = Counter()
        bad = 0
        h = hashlib.sha256()
        out = open(os.path.join(odir, 'compact_c%d.txt' % c), 'w')
        idx = 0
        with open(fn, 'rb') as fh:
            data = fh.read()
        h.update(data)
        for line in data.decode().split('\n'):
            if not line or line.startswith('#'):
                continue
            k_s, rest = line.split(' ', 1)
            k = int(k_s)
            el = ast.literal_eval(rest)
            ok = (k in (2, 3, 4) and len(el) == 7 and len(set(el)) == 7
                  and all(0 <= i <= j < k and 1 <= s <= 6 for (i, j), s in el)
                  and sum(1 for _, s in el if s >= 2) == c
                  and all(sum(1 for (i, j), s in el if v in (i, j)) >= 3 for v in range(k)))
            if not ok:
                bad += 1
                print('INVALID', c, idx, line)
            key = min(tuple(sorted((tuple(sorted((p[i], p[j]))), s) for (i, j), s in el)) for p in perms[k])
            if (k, key) in seen:
                bad += 1
                print('DUPLICATE ORBIT', c, idx, line)
            seen.add((k, key))
            cnt[k] += 1
            out.write('%d %d %s\n' % (idx, k, ' '.join('%d %d %d' % (i, j, s) for (i, j), s in el)))
            idx += 1
        out.close()
        cmp = {k: (cnt[k], orb.get((k, c), 0)) for k in (1, 2, 3, 4)}
        eq = all(a == b for a, b in cmp.values())
        allok &= eq and bad == 0
        print('c %d: lines %d, invalid/duplicate %d, per k (lines, orbits) %s, equal %s, sha256 %s' % (
            c, idx, bad, cmp, eq, h.hexdigest()))
    print('ALL OK' if allok else 'FAILED')


if __name__ == '__main__':
    main()
