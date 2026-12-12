"""List every K line that the F/G lines of given certificate files use (seeds included), in the input
format of src/refg7m_exact_m2_claude.c ("M0 t p e p e ..."), for an independent re-decide
(notes/g7-close119-2026-11-claude.md, Section 5).

  python3 src/g7f_close119_klines.py OUT.txt[.gz] --cert PREFIX ... --seed PREFIX ... [--M 119,121,123]

--cert: files whose F/G lines (at the given M) are listed; --seed: further files that only supply
K lines.  Every PREFIX may be PREFIX.cert.txt or PREFIX.cert.txt.gz.  Ids must be unique over all
files (asserted).  Output: one plain line per distinct K line used, sorted by (source file, id);
one header line starting with "#" gives the counts per source file and per M.
"""
import sys, os, gzip, collections


def opener(prefix):
    for fn in (prefix + '.cert.txt', prefix + '.cert.txt.gz'):
        if os.path.exists(fn):
            return fn, (gzip.open(fn, 'rt') if fn.endswith('.gz') else open(fn))
    raise SystemExit('missing ' + prefix)


def main(a):
    out = a[0]
    certs = [a[i + 1] for i in range(len(a)) if a[i] == '--cert']
    seeds = [a[i + 1] for i in range(len(a)) if a[i] == '--seed']
    Ms = set(int(x) for x in a[a.index('--M') + 1].split(',')) if '--M' in a else None
    K, src = {}, {}
    used = collections.defaultdict(set)      # M -> ids
    for pf in certs + seeds:
        fn, fh = opener(pf)
        for line in fh:
            t = line.split()
            if not t or not line.endswith('\n'):
                continue
            if t[0] == 'K':
                cid = int(t[1])
                v = (int(t[2]), int(t[3]), tuple(int(x) for x in t[4:]))
                assert cid not in K or K[cid] == v, (cid, fn)
                if cid not in K:
                    K[cid], src[cid] = v, '/'.join(fn.split('/')[-2:])
            elif t[0] in 'FG' and pf in certs:
                M = int(t[1])
                if Ms is None or M in Ms:
                    used[M].add(int(t[2]))
        fh.close()
    ids = set().union(*used.values()) - {-1}
    missing = [i for i in ids if i not in K]
    assert not missing, missing[:10]
    per_src = collections.Counter(src[i] for i in ids)
    lines = sorted(ids, key=lambda i: (src[i], i))
    op = gzip.open if out.endswith('.gz') else open
    with op(out, 'wt') as fo:
        fo.write('# %d distinct K lines used by the F/G lines at M = %s of %s (seeds: %s); per source file: %s; '
                 'ids used per M: %s; empty-core (id -1) refs: %s.  Format "M0 t p e p e ...": the claim '
                 'H_{M0}(prod p^e) <= t (input of src/refg7m_exact_m2_claude.c).\n' % (
                     len(lines), ','.join(map(str, sorted(used))), ' '.join(certs), ' '.join(seeds),
                     dict(sorted(per_src.items())), {M: len(v) for M, v in sorted(used.items())},
                     any(-1 in v for v in used.values())))
        for i in lines:
            M0, t, pe = K[i]
            fo.write('%d %d %s\n' % (M0, t, ' '.join(map(str, pe))))
    print(len(lines), dict(per_src))


if __name__ == '__main__':
    main(sys.argv[1:])
