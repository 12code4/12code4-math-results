"""Exact (big-integer, no rounding) max_s D(s) for certificate files, via the closed form."""
import sys, time, hashlib
from fractions import Fraction as F
import numpy as np
from exactref import exact_closed_form

for path in sys.argv[1:]:
    t0 = time.time()
    sha = hashlib.sha256(open(path, 'rb').read()).hexdigest()
    d = np.load(path)
    H = d['H']; k = int(d['k']); a = int(d['a']); m = int(d['m']); sc = int(d['scale_bits'])
    best, Den, arg = exact_closed_form(H, k, a, m, sc)
    v = F(best, Den)
    print(dict(file=path, sha256=sha, k=k, a=a, exact_max=float(v), exact_max_neg=(best < 0),
               argmax=arg[:10], n_argmax=len(arg), num_bits=best.bit_length(), den_bits=Den.bit_length(),
               seconds=round(time.time() - t0, 1)), flush=True)
