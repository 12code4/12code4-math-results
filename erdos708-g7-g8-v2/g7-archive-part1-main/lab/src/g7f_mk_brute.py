"""Write random small sets with their brute-force max_t h_cap (all t mod Pi), for the C acceptance
test of g7f_window.c --max.  Usage: python g7f_mk_brute.py N SEED PIMAX > file"""
import sys, random, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from g7f_test_window import brute_max
from g7f_window import WindowBB

N, seed, pimax = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = random.Random(seed)
done = 0
while done < N:
    n = rng.randint(3, 7)
    M = rng.randint(8, 48)
    A = sorted(set(rng.randint(2, M - 1) for _ in range(n - 1)) | {M})
    W = WindowBB(A)
    Pi = 1
    for p in W.primes:
        Pi *= p ** W.c[p]
    if Pi > pimax:
        continue
    b, _ = brute_max(A)
    print("S", " ".join(map(str, A)), "#", b, flush=True)
    done += 1
