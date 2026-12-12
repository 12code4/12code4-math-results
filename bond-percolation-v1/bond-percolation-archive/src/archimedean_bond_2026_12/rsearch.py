"""Search over references for a general Region, oracle = claude_indep_check."""
import subprocess, os, tempfile, sys
from fractions import Fraction as F
from front import crit, get_pattern
from search import ref_on_surface, CIC

def check(R, p, a, c, y, kind):
    fd, path = tempfile.mkstemp(prefix="r", suffix=".txt", dir="/tmp"); os.close(fd)
    R.write_input(path, p, a, c, y, kind)
    out = subprocess.run([CIC, path], capture_output=True, text=True).stdout
    os.unlink(path)
    if "RESULT" not in out: raise RuntimeError(out[-500:])
    return "RESULT: VERIFIED" in out

def best_p(R, a, c, kind, lo, hi, iters=16):
    y = ref_on_surface(a, c, kind)
    lo, hi = F(lo), F(hi)
    for _ in range(iters):
        mid = F(round(float((lo + hi) / 2) * 10**9), 10**9)
        ok = check(R, mid, a, c, y, kind)
        if (kind == "lower") == ok: lo = mid
        else: hi = mid
    return float(lo if kind == "lower" else hi)

def opt(R, kind, a0, c0, step0, lo, hi, rounds=3, log=print):
    a, c, step = F(a0), F(c0), F(step0)
    best = best_p(R, a, c, kind, lo, hi)
    better = (lambda x, y: x > y) if kind == "lower" else (lambda x, y: x < y)
    for r in range(rounds):
        moved = True
        while moved:
            moved = False
            for da, dc in [(step, 0), (-step, 0), (0, step), (0, -step), (step, -step), (-step, step), (step, step), (-step, -step)]:
                na, nc = a + da, c + dc
                if not (0 < na < 1 and 0 < nc < 1): continue
                try: v = best_p(R, na, nc, kind, lo, hi)
                except AssertionError: continue
                if better(v, best):
                    a, c, best, moved = na, nc, v, True
        step /= 3
        log(f"  round {r}: a={float(a):.6f} c={float(c):.6f} p={best:.7f}")
    return a, c, best
