# Reuse of REF-2's own XV7 checker (results/hall_dec3/referee_s27_s29/xv7/, independent of the authors) at c = 3/5, 13/20.
import sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/results/hall_dec3/referee_s27_s29/xv7')
from fractions import Fraction as F
import run as R
c = F(sys.argv[1]); n1, n2 = int(sys.argv[2]), int(sys.argv[3])
# float last failing n near the claimed n0
last = None
for n in range(max(20, n1 - 40), n1 + 10):
    if not R.fl_pass_points(n, c): last = n
print('c=%s float last n with no float-pass point in [%d,%d]: %s' % (c, max(20, n1 - 40), n1 + 9, last), flush=True)
nf, unk, fp = R.certify_false_all(n1 - 1, c)
print('c=%s n=%d: certified FALSE at %d/1455; not-false %s; parts %s' % (c, n1 - 1, nf, unk[:5], fp), flush=True)
bad = []; t0 = time.time()
for n in range(n1, n2 + 1):
    pt, npts = R.certify_pass(n, c)
    if pt is None: bad.append(n)
print('c=%s RESULT every n in [%d,%d]: uncertified %s (%.0fs)' % (c, n1, n2, bad, time.time() - t0), flush=True)
