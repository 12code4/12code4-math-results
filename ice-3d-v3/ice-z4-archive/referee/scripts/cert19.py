"""Exact independent re-evaluation of the n=19 certificate: w = T v for all b, then max w(b)/v(b)."""
import sys, time
from fractions import Fraction
import numpy as np
sys.path.insert(0, '.')
from lib import quotient_graph
from tv import full_w, sweep

LAM = [[19, 0, 0], [3, 1, 0], [7, 0, 1]]
n, E, _ = quotient_graph(LAM)
order = list(map(int, open('order19.txt').read().split()))
assert sorted(order) == list(range(len(E)))
B = [0, 13, 7]  # earliest-finished sites under this order (from plan2.py)
v = np.fromfile('V19.u64', dtype='<u8')
assert len(v) == 1 << n and int(v.min()) >= 1
P = (1 << 61) - 1
mode = sys.argv[1] if len(sys.argv) > 1 else 'all'
if mode == 'time1':
    t = time.time(); sweep(v, n, E, order, 6, 3, None, {s: 0 for s in B}); print('one slice mod 2^64: %.1fs' % (time.time() - t)); sys.exit()
t = time.time()
w64 = full_w(v, n, E, order, 6, 3, None, B); t1 = time.time() - t; print('mod 2^64 done %.1fs' % t1, flush=True)
np.save('w64.npy', w64)
t = time.time()
wp = full_w(v % np.uint64(P), n, E, order, 6, 3, P, B); t2 = time.time() - t; print('mod p done %.1fs' % t2, flush=True)
np.save('wp.npy', wp)
