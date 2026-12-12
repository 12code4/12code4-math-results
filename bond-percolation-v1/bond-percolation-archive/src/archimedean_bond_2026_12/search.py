"""Parameter search with claude_indep_check as the oracle (float search; certificates separate)."""
import subprocess, sys, os, tempfile
from fractions import Fraction as F
from front import *

CIC = os.environ.get("CIC", "/tmp/cic")

def ref_on_surface(a, c, kind, den=10**10):
    ys = (1 - a - c) / (1 - a * c)
    if kind == "lower": y = F((ys * den).__floor__() - 1, den)
    else: y = F((ys * den).__ceil__() + 1, den)
    cr = crit(a, c, y)
    assert (cr < 0) if kind == "lower" else (cr > 0)
    assert 0 <= y <= 1
    return y

def check(pat, k, l, p, a, c, y, kind, tag="s"):
    fd, path = tempfile.mkstemp(prefix=tag, suffix=".txt", dir="/tmp"); os.close(fd)
    write_input(path, pat, k, l, p, a, c, y, kind)
    out = subprocess.run([CIC, path], capture_output=True, text=True).stdout
    os.unlink(path)
    return "RESULT: VERIFIED" in out, out

def best_p(pat, k, l, a, c, kind, lo, hi, iters=22):
    """Lower: largest p verified (lattice(p) <=st ref).  Upper: smallest p verified."""
    y = ref_on_surface(a, c, kind)
    if not (0 <= y <= 1): return None
    lo, hi = F(lo), F(hi)
    for _ in range(iters):
        mid = F(round(float((lo + hi) / 2) * 10**9), 10**9)
        ok, _ = check(pat, k, l, mid, a, c, y, kind)
        if kind == "lower":
            if ok: lo = mid
            else: hi = mid
        else:
            if ok: hi = mid
            else: lo = mid
    return float(lo if kind == "lower" else hi)

if __name__ == "__main__":
    name, k, l, kind = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    pat = get_pattern(name)
    import itertools
    grid = [F(x, 100) for x in range(int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]))]
    for a in grid:
        for c in grid:
            r = best_p(pat, k, l, a, c, kind, 0.30, 0.55, iters=14)
            print(float(a), float(c), r, flush=True)
