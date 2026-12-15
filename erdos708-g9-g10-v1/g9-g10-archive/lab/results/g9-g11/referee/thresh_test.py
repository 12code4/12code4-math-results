"""Decision-mode consistency on real representatives: with mh = max-mode value, decision at
T = mh-1 must FAIL and at T = mh must be OK; the FAIL window (residues -> CRT, lifts) is
re-evaluated by an independent ILP."""
import subprocess, sys, random
sys.argv = [sys.argv[0], "0"]
from sound_sample import h_ilp, vp
random.seed(3)
sets = [l for l in open("../rep_n9.txt") if max(map(int, l.split())) <= 45]
sets = random.sample(sets, min(8, len(sets)))
ok = 0
for s in sets:
    A = list(map(int, s.split())); M = max(A)
    e = {}
    for a in A:
        for p in (2, 3, 5, 7, 11, 13):
            v = vp(a, p)
            if v: e[p] = e.get(p, 0) + v
    mh = int(subprocess.run(["./ref_hmax_m", "0", "max"], input=s, capture_output=True, text=True).stdout.split("maxh=")[1].split()[0])
    lo = subprocess.run(["./ref_hmax_m", str(mh - 1)], input=s, capture_output=True, text=True).stdout
    hi = subprocess.run(["./ref_hmax_m", str(mh)], input=s, capture_output=True, text=True).stdout
    # parse " p:r mod R"
    toks = lo.split(" res ")[1].split() if "FAIL" in lo else []
    trip = [(int(toks[k].split(":")[0]), int(toks[k].split(":")[1]), int(toks[k + 2])) for k in range(0, len(toks), 3)]
    x0, mod = 0, 1
    for p, r_, m in trip:
        k_ = ((r_ - x0) * pow(mod, -1, m)) % m; x0, mod = x0 + mod * k_, mod * m
    att = max(h_ilp(e, x0 + j * mod + mod * 10 ** 6, M) for j in range(14)) if trip else -1
    good = ("FAIL" in lo) and (" OK " in hi) and att == mh
    ok += good
    print(A, "maxh", mh, "T=mh-1:", "FAIL" if "FAIL" in lo else "OK", "T=mh:", "OK" if " OK " in hi else "FAIL", "ILP h on FAIL window", att, "consistent" if good else "INCONSISTENT", flush=True)
print("consistent", ok, "of", len(sets))
