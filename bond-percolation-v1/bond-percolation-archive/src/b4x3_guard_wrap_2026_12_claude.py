#!/usr/bin/env python3
"""b4x3_guard_wrap_2026_12_claude.py -- runs src/b4x3_upper_m2_claude.py UNCHANGED (same argv), with one extra check
added to the exact flow re-check of archimedean_regions.certify: the explicit int64 overflow guard proposed by the
Entry 40 referee (fix 3; owner question Q31, still open).

kagome_regions.verify_flow (int64 path) accumulates per-node balances with np.add.at in int64. It bounds each arc flow
by sum|W| < 2^61, but a node of in/out-degree up to ~91 could in principle sum past 2^63. The guard below checks,
before calling the original verify_flow, that every arc flow is >= 0 and that S = sum of all arc flows (computed
exactly, by a 31-bit split, as a Python int) is < 2^62. Then every partial sum in np.add.at lies in (-2^62, 2^62),
and bal + max(-W, 0) lies in (-2^62, 2^62 + 2^60): no int64 overflow is possible, so the int64 re-check is exact.
The guard result is logged as a GUARD line. If the guard fails, the certificate is reported as not verified.
Usage: identical to b4x3_upper_m2_claude.py.
"""
import atexit, os, resource, runpy, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kagome_regions as kr

_orig = kr.verify_flow


def exact_sum_int64(a):
    a = np.asarray(a, dtype=np.int64)
    assert np.all(a >= 0)
    hi, lo = a >> 31, a & ((1 << 31) - 1)          # each element: hi < 2^32, lo < 2^31; N < 2^30 terms
    return int(hi.sum(dtype=np.int64)) * (1 << 31) + int(lo.sum(dtype=np.int64))


def guarded_verify_flow(N, lo, hi, W, flow):
    if isinstance(W, np.ndarray) and W.dtype == np.int64 and isinstance(flow, np.ndarray) and flow.dtype == np.int64:
        nonneg = bool(np.all(flow >= 0))
        S = exact_sum_int64(flow) if nonneg else None
        wmax = int(np.abs(W).max())
        ok = nonneg and S < (1 << 62) and wmax < (1 << 60)
        print("  GUARD int64: arcs %d, all flows >= 0: %s, sum of arc flows S = %s (< 2^62 = %d: %s), "
              "max|W| = %d (< 2^60: %s) -> %s" % (len(flow), nonneg, S, 1 << 62, S is not None and S < (1 << 62),
                                                  wmax, wmax < (1 << 60), "OK" if ok else "FAILED"), flush=True)
        if not ok:
            return False
    return _orig(N, lo, hi, W, flow)


kr.verify_flow = guarded_verify_flow


@atexit.register
def _usage():
    a, b = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    print("  USAGE cpu self %.1fs (user %.1f + sys %.1f), children %.1fs; peak RSS self %.2f GB, largest child %.2f GB"
          % (a.ru_utime + a.ru_stime, a.ru_utime, a.ru_stime, b.ru_utime + b.ru_stime, a.ru_maxrss / 2**20,
             b.ru_maxrss / 2**20), flush=True)


drv = os.path.join(HERE, "b4x3_upper_m2_claude.py")
sys.argv = [drv] + sys.argv[1:]
runpy.run_path(drv, run_name="__main__")
