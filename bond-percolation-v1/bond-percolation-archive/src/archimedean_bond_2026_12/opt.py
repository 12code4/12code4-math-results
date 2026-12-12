"""Coordinate search over (a, c) for the best certified-by-oracle p (float search)."""
import sys
from fractions import Fraction as F
from search import best_p, get_pattern

def run(name, k, l, kind, a0, c0, step0, lo, hi, rounds=6):
    pat = get_pattern(name)
    a, c, step = F(a0), F(c0), F(step0)
    best = best_p(pat, k, l, a, c, kind, lo, hi, iters=16)
    better = (lambda x, y: x > y) if kind == "lower" else (lambda x, y: x < y)
    for r in range(rounds):
        moved = True
        while moved:
            moved = False
            for da, dc in [(step, 0), (-step, 0), (0, step), (0, -step), (step, -step), (-step, step), (step, step), (-step, -step)]:
                na, nc = a + da, c + dc
                if not (0 < na < 1 and 0 < nc < 1): continue
                try: v = best_p(pat, k, l, na, nc, kind, lo, hi, iters=16)
                except AssertionError: continue
                if v is not None and better(v, best):
                    a, c, best, moved = na, nc, v, True
                    print(f"  a={float(a):.6f} c={float(c):.6f} p={best:.7f}", flush=True)
        step /= 3
    print("BEST", name, k, l, kind, float(a), float(c), best, flush=True)
    return a, c, best

if __name__ == "__main__":
    a = sys.argv
    run(a[1], int(a[2]), int(a[3]), a[4], F(a[5]), F(a[6]), F(a[7]), float(a[8]), float(a[9]), int(a[10]) if len(a) > 10 else 4)
