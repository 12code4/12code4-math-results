# Summary of eval_<band>.tsv: per bit, claims OK / NOT-CONFIRMED, and how the own thresholds compare with the list.
import sys, os, collections
band, out = sys.argv[1], sys.argv[2]
claims = [l.split('\t') for l in open(os.path.join(out, 'claims_%s.tsv' % band)) if not l.startswith('#')]
ev = {}
for l in open(os.path.join(out, 'eval_%s.tsv' % band)):
    if l.startswith('#'):
        continue
    p = l.rstrip('\n').split('\t')
    ev[(int(p[0]), p[1])] = p
print(open(os.path.join(out, 'struct_%s.txt' % band)).read().strip())
print('claims (n, bit) with a dropped bit: %d; evaluated: %d' % (len(claims), len(ev)))
c = collections.Counter(); prev = collections.Counter()
bad = []
for p in claims:
    k = (int(p[0]), p[1])
    if k not in ev:
        c[(p[1], 'NOT-EVALUATED')] += 1
        continue
    e = ev[k]
    c[(p[1], e[3])] += 1
    prev[(p[1], e[6].split('(')[0])] += 1
    if e[3] != 'OK':
        bad.append(e)
for bit in ['X6', 'XV', 'D1', 'D2c', 'D2n', 'CNT']:
    print('%-4s OK %4d  NOT-CONFIRMED %3d  NOT-EVALUATED %3d   prev-M check: own fails there %4d, own passes there %4d, n/a %4d'
          % (bit, c[(bit, 'OK')], c[(bit, 'NOT-CONFIRMED')], c[(bit, 'NOT-EVALUATED')], prev[(bit, 'fail')],
             prev[(bit, 'PASS')], prev[(bit, '-')]))
for e in bad:
    print('NOT-CONFIRMED', '\t'.join(e))
print('VERDICT band %s: %s' % (band, 'all dropped bits confirmed by own rows' if not bad and len(ev) == len(claims)
                                else 'see NOT-CONFIRMED / NOT-EVALUATED lines'))
