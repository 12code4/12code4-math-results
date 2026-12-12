"""Cross-check the C solver (reductions R1-R3 + cover DFS) against brute force:
for random small sets A, max over x in [0, Q) of h(A, I_x) by the Python DP,
Q = prod p^{e_p} (h(A, I_x) is Q-periodic in x by R1, which is a one-line
consequence of capping and needs no pattern reduction)."""
import random, subprocess, sys, os
sys.path.insert(0, os.path.dirname(__file__))
from hdp import demand, h_window

HERE = os.path.dirname(os.path.abspath(__file__))
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
ntest = int(sys.argv[2]) if len(sys.argv) > 2 else 200
QMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 4000
done = 0
mism = 0
hist = {}
while done < ntest:
    M = random.randint(8, 30)
    n = random.randint(int(os.environ.get("NMIN", "2")), min(7, M - 1))
    A = sorted(set(random.sample(range(2, M), n - 1)) | {M})
    E = demand(A)
    Q = 1
    for p, e in E.items():
        Q *= p ** e
    if Q > QMAX:
        continue
    bf = max(h_window(A, x, want_cover=False, E=E)[0] for x in range(Q))
    out = subprocess.run([os.path.join(HERE, "hmax")] + [str(a) for a in A], capture_output=True, text=True).stdout
    c = int([l for l in out.splitlines() if l.startswith("MAXH")][0].split()[1])
    done += 1
    hist[bf] = hist.get(bf, 0) + 1
    if c != bf:
        mism += 1
        print("MISMATCH", A, "bruteforce", bf, "C", c)
print("tests", done, "mismatches", mism, "distribution of max h:", dict(sorted(hist.items())))
