"""Erdős #708, induction lane (2026-12-01): LP1 on gap-smooth sets.

Theorem SR (Entry 22) reduces g(n) <= 2n, given g(n-1) <= 2n-2, to n-sets A with
max A = M and A inside GS(M; 2n-2).  Theorem LPR gives h <= ceil(LP1) + omega(P) - 1,
and gap-smooth numbers are (2n-2)-smooth, so omega(P) <= pi(2n-2).  Hence

    LP1(A, I) <= 2n - pi(2n-2) + 1  on every gap-smooth n-set and window  ==>  g(n) <= 2n.

This script measures max LP1 / n over windows (random, [1, M], CRT-spread and a
residue hill-climb) on gap-smooth sets: all of them for small n, random samples for
larger n.  Lower bounds on max_I LP1 only (windows are searched, not exhausted).

GS(L; r): d <= L that are not W'-packable at (r, 2) (paper, Def. 2.2), i.e.
Omega(d) >= 3, floor(L/d) < r+1, floor(L/(d/p)) < r+1 for every prime p | d, and no
split d = u*v into composites with floor(L/max) >= r+1 and floor(L/min) >= r+2.

LP1 (box LP): min sum_t w_t, sum_t min(v_p(t), e_p) w_t >= e_p, 0 <= w_t <= 1.
"""
import sys, math, random, itertools, argparse, time
import numpy as np
from scipy.optimize import linprog


def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]


def factor(d, ps):
    f = {}
    for p in ps:
        if p * p > d: break
        while d % p == 0: f[p] = f.get(p, 0) + 1; d //= p
    if d > 1: f[d] = f.get(d, 0) + 1
    return f


def omega_big(f): return sum(f.values())


def divisors(f):
    ds = [1]
    for p, k in f.items():
        ds = [x * p**j for x in ds for j in range(k + 1)]
    return ds


def is_gs(d, L, r, ps):
    f = factor(d, ps)
    if max(f) > r: return False                  # not r-smooth -> packable (paper Lemma GS)
    if omega_big(f) < 3: return False
    if L // d >= r + 1: return False
    for p in f:
        if L // (d // p) >= r + 1: return False
    for u in divisors(f):
        v = d // u
        if u > v: continue
        if omega_big(factor(u, ps)) < 2 or omega_big(factor(v, ps)) < 2: continue
        if L // v >= r + 1 and L // u >= r + 2: return False
    return True


def gs_list(L, r):
    ps = primes_upto(max(r, 2))
    out = []
    lo = L // (r + 1)
    for d in range(max(lo, 8), L + 1):
        # quick smoothness filter
        x = d
        for p in ps:
            while x % p == 0: x //= p
        if x != 1: continue
        if is_gs(d, L, r, ps): out.append(d)
    return out


def demand(A, ps):
    e = {}
    for a in A:
        for p, k in factor(a, ps).items(): e[p] = e.get(p, 0) + k
    return e


def window_vals(x, M, e):
    """capped valuation matrix (len(e) x M) for t = x+1..x+M."""
    rows = []
    for p, ep in e.items():
        v = np.zeros(M, dtype=np.int64)
        j, q = 1, p
        while j <= ep:
            off = (-(x + 1)) % q
            if off >= M: break
            v[off::q] += 1
            j += 1; q *= p
        rows.append(v)
    return np.array(rows)


def lp1(x, M, e):
    V = window_vals(x, M, e)
    # aggregate identical columns
    cols, counts = np.unique(V.T, axis=0, return_counts=True)
    keep = cols.sum(axis=1) > 0
    cols, counts = cols[keep], counts[keep]
    if len(cols) == 0: return float("inf")
    b = np.array(list(e.values()), dtype=float)
    res = linprog(np.ones(len(cols)), A_ub=-cols.T.astype(float), b_ub=-b,
                  bounds=list(zip([0]*len(cols), counts)), method="highs")
    return res.fun if res.status == 0 else float("inf")


def search_windows(A, rnd, n_rand=40, n_climb=150):
    M = max(A); ps = primes_upto(M); e = demand(A, ps)
    best, bestx = lp1(0, M, e), 0
    mods = {p: p ** (int(math.log(M, p)) + 2) for p in e}
    P = math.prod(mods.values())
    def crt(res):
        x = 0
        for p, m in mods.items():
            Mi = P // m; x += res[p] * Mi * pow(Mi, -1, m)
        return x % P
    for _ in range(n_rand):
        res = {p: rnd.randrange(m) for p, m in mods.items()}
        x = crt(res); val = lp1(x, M, e)
        if val > best: best, bestx, bres = val, x, res
    # hill climb on residues from the best random start
    res = {p: rnd.randrange(m) for p, m in mods.items()}
    cur = lp1(crt(res), M, e)
    for _ in range(n_climb):
        p = rnd.choice(list(mods)); old = res[p]
        res[p] = rnd.randrange(mods[p]); val = lp1(crt(res), M, e)
        if val >= cur: cur = val
        else: res[p] = old
        if cur > best: best, bestx = cur, crt(res)
    return best, bestx


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--Ms", type=str, default="")       # comma list; default: all M with |GS|>=n
    ap.add_argument("--sets", type=int, default=30)     # random sets per M (0 = all)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--climb", type=int, default=150)
    ap.add_argument("--mstride", type=int, default=1)
    ap.add_argument("--mauto", type=int, default=0)   # pick this many M with M in GS(M; r), spread out
    a = ap.parse_args()
    n, r = a.n, 2 * a.n - 2
    rnd = random.Random(a.seed)
    Mmax = r * r * (r + 2)
    Ms = [int(s) for s in a.Ms.split(",")] if a.Ms else range(8, Mmax + 1, a.mstride)
    if a.mauto:
        psr = primes_upto(r)
        cand = [M for M in range(8, Mmax + 1) if is_gs(M, M, r, psr)]
        step = max(1, len(cand) // a.mauto)
        Ms = cand[::step]
        print(f"{len(cand)} M with M in GS(M; r); testing {len(Ms)}", flush=True)
    pi_r = len(primes_upto(r))
    thr = 2 * n - pi_r + 1
    print(f"n={n} r={r} pi(r)={pi_r} target LP1<={thr}  (M range {min(Ms)}..{max(Ms)})", flush=True)
    worst = (0, None)
    t0 = time.time()
    for M in Ms:
        G = gs_list(M, r)
        if M not in G or len(G) < n: continue
        rest = [d for d in G if d != M]
        total = math.comb(len(rest), n - 1)
        if a.sets == 0 or total <= a.sets:
            fam = [list(c) + [M] for c in itertools.combinations(rest, n - 1)]
        else:
            fam = [rnd.sample(rest, n - 1) + [M] for _ in range(a.sets)]
        mloc = 0
        for A in fam:
            val, x = search_windows(A, rnd, n_rand=20, n_climb=a.climb)
            mloc = max(mloc, val)
            if val > worst[0]: worst = (val, (sorted(A), x))
        print(f"M={M} |GS|={len(G)} sets={len(fam)}/{total} maxLP1={mloc:.3f} ratio={mloc/n:.3f}", flush=True)
    print(f"WORST LP1={worst[0]:.4f} ratio={worst[0]/n:.4f} target={thr} set/window={worst[1]} time={time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
