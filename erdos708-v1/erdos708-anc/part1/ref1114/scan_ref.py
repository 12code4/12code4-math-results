"""Referee (ref1114): exact max TV over n-subsets A of GS(M; 2n-2) with M in A, every M < r^2(r+2).

Usage: python3 scan_ref.py n BB_BINARY [Mlo Mhi [binary args]]
- GS via the threshold M*(d) (least M at which d becomes W'-packable at (r,2)); identical to the
  definition because every packing option is a condition "M >= threshold".  Cross-checked against
  gs_ref.packable2 (direct definition) on a sample, see --check.
- m_p(e; M) from the definition: sort v_p(t), t = 1..M, decreasingly; least m with top-m sum >= e.
- max TV by the C branch and bound (tvmax_bb.c); each optimum re-evaluated from its witness with
  exact integer arithmetic (prod A as a Python int, trial division), and the witness re-checked
  to be an n-set inside GS(M; r) (direct definition) containing M.
No repo imports besides gs_ref.py in this folder.
"""
import sys, time, subprocess, platform, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gs_ref import spf_table, factor, divisors_from, packable2


def mstar(d, r, spf):
    """least M >= d with d W'-packable at (r, 2) in window length M."""
    f = factor(d, spf)
    if sum(f.values()) <= 2:
        return d
    best = d * (r + 1)                      # (1,0)
    for p in f:                             # (1,1)
        best = min(best, (d // p) * (r + 1))
    for a in divisors_from(f):              # (2,0)
        b = d // a
        big, small = max(a, b), min(a, b)
        best = min(best, max(big * (r + 1), small * (r + 2)))
    return max(d, best)


def vp(t, p):
    c = 0
    while t % p == 0:
        t //= p; c += 1
    return c


def mp_table(p, M, n):
    vals = sorted((vp(t, p) for t in range(1, M + 1)), reverse=True)[:n]
    cum = [0]
    for v in vals:
        cum.append(cum[-1] + v)
    Emax = cum[n]
    tab = []
    for e in range(Emax + 1):
        m = 0
        while cum[m] < e:
            m += 1
        tab.append(m)
    return Emax, tab


def tv_exact(A, M):
    """TV(A) recomputed from scratch: prod A as an integer, its factorization, m_p from sorting."""
    P = 1
    for a in A:
        P *= a
    tv = 0
    x = P
    for p in range(2, M + 1):
        if x == 1:
            break
        if all(p % q for q in range(2, int(p ** 0.5) + 1)):
            e = 0
            while x % p == 0:
                x //= p; e += 1
            if e:
                vals = sorted((vp(t, p) for t in range(1, M + 1)), reverse=True)
                s = 0; m = 0
                while s < e:
                    s += vals[m]; m += 1
                tv += m
    assert x == 1
    return tv


def main():
    n = int(sys.argv[1]); bb = sys.argv[2]
    r = 2 * n - 2
    Mtop = r * r * (r + 2) - 1
    Mlo = int(sys.argv[3]) if len(sys.argv) > 3 else n + 1
    Mhi = int(sys.argv[4]) if len(sys.argv) > 4 else Mtop
    t0 = time.time()
    spf = spf_table(Mtop + 1)
    ms = np.zeros(Mtop + 2, dtype=np.int64)
    for d in range(2, Mtop + 1):
        ms[d] = mstar(d, r, spf)
    # GS(M; r) = {2 <= d <= M : M < M*(d)}
    feas = []
    for M in range(max(Mlo, n + 1), Mhi + 1):
        if ms[M] <= M:
            continue  # M itself packable -> M not in GS
        G = [int(d) for d in np.nonzero(ms[2:M + 1] > M)[0] + 2]
        if len(G) >= n:
            feas.append((M, G))
    tgs = time.time() - t0
    print(f"# ref1114 scan n={n} r={r} M in [{max(Mlo, n+1)},{Mhi}] (Mtop=r^2(r+2)-1={Mtop}); "
          f"machine {platform.node()} {os.cpu_count()} cpus; python {platform.python_version()}")
    print(f"# feasible M (M in GS, |GS|>=n): {len(feas)}; GS enumeration {tgs:.1f}s")
    # build solver input
    blocks = []
    for M, G in feas:
        primes = sorted({p for d in G for p in factor(d, spf)})
        others = [d for d in G if d != M]
        facs = {d: factor(d, spf) for d in G}
        others.sort(key=lambda d: -d) if os.environ.get("REF_ORDER") == "desc" else others.sort(key=lambda d: (-sum(facs[d].values()), -d))
        lines = [f"{M} {len(others)} {len(primes)} {n}",
                 " ".join(str(facs[M].get(p, 0)) for p in primes)]
        for p in primes:
            Emax, tab = mp_table(p, M, n)
            lines.append(f"{Emax} " + " ".join(map(str, tab)))
        for d in others:
            lines.append(f"{d} " + " ".join(str(facs[d].get(p, 0)) for p in primes))
        blocks.append("\n".join(lines))
    if os.environ.get("REF_DUMP"):
        open(os.environ["REF_DUMP"], "w").write("\n".join(blocks) + "\n")
        print(f"# solver input dumped to {os.environ['REF_DUMP']}")
        return
    t1 = time.time()
    out = subprocess.run([bb] + sys.argv[5:], input="\n".join(blocks) + "\n", capture_output=True, text=True,
                         check=True).stdout.split("\n")
    tbb = time.time() - t1
    gsz = {M: len(G) for M, G in feas}
    gset = {M: G for M, G in feas}
    overall = -1; argM = []
    nbad = 0
    for line in out:
        if not line.strip():
            continue
        toks = line.split()
        info = " ".join(t for t in toks[3:] if "=" in t)
        f = [int(t) for t in toks if "=" not in t]
        M, best, nodes, wit = f[0], f[1], f[2], f[3:]
        A = sorted(wit + [M])
        # re-evaluation
        ok = (len(set(A)) == n and len(A) == n and max(A) == M
              and all(not packable2(a, M, r, spf) for a in A) and set(A) <= set(gset[M]))
        tv = tv_exact(A, M)
        if not ok or tv != best:
            nbad += 1
        print(f"M={M} |GS|={gsz[M]} maxTV={best} reeval={tv} ok={ok} nodes={nodes} {info} witness {A}")
        if best > overall:
            overall, argM = best, [M]
        elif best == overall:
            argM.append(M)
    print(f"# SUMMARY n={n}: feasible M = {len(feas)}"
          + (f" ({feas[0][0]}..{feas[-1][0]})" if feas else "")
          + f"; max TV = {overall} (2n = {2*n}) attained at {len(argM)} M, first {argM[:10]}; "
          f"re-evaluation failures {nbad}; B&B {tbb:.1f}s; total {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
