import sys, os, subprocess, tempfile, itertools
from fractions import Fraction as F
from region import Region, rect
from front import get_pattern
from et_refs import ref_L1, ref_U1
from rsearch import CIC

def check(R, p, refq, kind):
    fd, path = tempfile.mkstemp(prefix="e", suffix=".txt", dir="/tmp"); os.close(fd)
    R.write_input(path, p, refq, kind=kind)
    out = subprocess.run([CIC, path], capture_output=True, text=True).stdout
    os.unlink(path)
    if "RESULT" not in out: raise RuntimeError(out[-400:])
    return "RESULT: VERIFIED" in out

def bestp(R, params, kind, lo, hi, iters=15):
    try:
        refq, _ = (ref_L1 if kind == "lower" else ref_U1)(*params)
    except (AssertionError, ZeroDivisionError):
        return None
    lo, hi = F(lo), F(hi)
    for _ in range(iters):
        mid = F(round(float((lo + hi) / 2) * 10**9), 10**9)
        ok = check(R, mid, refq, kind)
        if (kind == "lower") == ok: lo = mid
        else: hi = mid
    return float(lo if kind == "lower" else hi)

def opt(R, kind, x0, step, lo, hi, rounds=3, log=print):
    x = [F(t) for t in x0]; step = F(step)
    best = bestp(R, x, kind, lo, hi)
    better = (lambda a, b: b is None or (a is not None and a > b)) if kind == "lower" else (lambda a, b: b is None or (a is not None and a < b))
    for r in range(rounds):
        moved = True
        while moved:
            moved = False
            for d in range(len(x)):
                for sgn in (1, -1):
                    nx = list(x); nx[d] += sgn * step
                    if not all(0 < t < 1 for t in nx): continue
                    v = bestp(R, nx, kind, lo, hi)
                    if v is not None and better(v, best):
                        x, best, moved = nx, v, True
        step /= 3
        log(f"  round {r}: {[round(float(t),6) for t in x]} p={best}")
    return x, best

if __name__ == "__main__":
    kind, k, l, oy = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    cells, L = rect(k, l)
    R = Region(cells, L, get_pattern("et"), 0, oy)
    print("n =", len(R.boundary), flush=True)
    if kind == "lower": x, b = opt(R, kind, [0.4, 0.4, 0.3], 0.05, 0.2, 0.5, rounds=int(sys.argv[5]))
    else: x, b = opt(R, kind, [0.5, 0.5, 0.5], 0.05, 0.38, 0.7, rounds=int(sys.argv[5]))
    print("BEST", kind, k, l, oy, [float(t) for t in x], b, flush=True)
