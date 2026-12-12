"""R46 (referee of Theorem C): independent exact h(A, I) for 7-sets, written from the definition (Entry 0 §1):
h(A, I) = min |B|, B a subset of the window I = {x+1, ..., x+M}, prod A | prod B.

Method: capped valuations v_p(t) -> min(v_p(t), e_p) for the primes p | prod A; bounded 0/1 knapsack DP over
residual-demand vectors (numpy, mixed radix); witness reconstructed and checked by big-integer divisibility.
A second exact method (DFS on the first unmet prime) cross-checks on small instances.
Also: the Theorem S (*) bound 2n - min Delta for the actual set (actual heavy labelling p^2 > M, singletons
included), from Lemma S1 / (Y1) as stated in large-n-lower-opus.md §4.1, re-implemented here.

Modes (all print one summary line per test family and a final verdict):
  python r46_exacth_claude.py selftest
  python r46_exacth_claude.py random SEED NSETS MMAX KIND     KIND in {S0 (A in S, no prime), S1 (A in S, >=1 prime),
                                                                      P (any 7-set with a prime element)}
  python r46_exacth_claude.py families SEED
  python r46_exacth_claude.py exhaust SEED NSETS MMAX QMAX     every window mod Q = prod p^e_p (Q <= QMAX), A in S
"""
import itertools, math, random, sys, time
import numpy as np


def factor(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def omega(n):
    return sum(factor(n).values())


def in_S(a):
    return omega(a) <= 2


def demand(A):
    e = {}
    for a in A:
        for p, k in factor(a).items():
            e[p] = e.get(p, 0) + k
    return e


def vp(t, p, cap):
    k = 0
    while k < cap and t % p == 0:
        t //= p
        k += 1
    return k


class Inst:
    def __init__(self, A):
        self.A = sorted(A)
        self.M = max(A)
        self.e = demand(A)
        self.primes = sorted(self.e)
        self.E = [self.e[p] for p in self.primes]
        self.rad = []
        r = 1
        for x in self.E:
            self.rad.append(r)
            r *= x + 1
        self.S = r
        self.Q = 1
        for p in self.primes:
            self.Q *= p ** self.e[p]
        if r <= 400000:
            idx = np.arange(r)
            self.D = np.stack([(idx // self.rad[i]) % (self.E[i] + 1) for i in range(len(self.E))], axis=1)
        else:
            self.D = None
        self.P = 1
        for a in self.A:
            self.P *= a

    def vec(self, t):
        return tuple(vp(t, p, c) for p, c in zip(self.primes, self.E))

    def groups(self, x):
        g = {}
        for t in range(x + 1, x + self.M + 1):
            v = self.vec(t)
            if any(v):
                g.setdefault(v, []).append(t)
        return g

    def h_dp(self, x, witness=True):
        g = self.groups(x)
        INF = 127
        dp = np.full(self.S, INF, dtype=np.int16)
        dp[0] = 0
        rad = np.array(self.rad)
        layers = []
        for v, ts in g.items():
            nd = np.maximum(self.D - np.array(v), 0) @ rad
            for t in ts[:sum(self.E)]:
                new = np.minimum(dp, dp[nd] + 1)
                if witness:
                    layers.append((t, nd, dp))
                dp = new
        top = sum(c * r for c, r in zip(self.E, self.rad))
        h = int(dp[top])
        if not witness:
            return h, None
        # reconstruct
        B = []
        r = top
        cur = dp
        for t, nd, prev in reversed(layers):
            if cur[r] != prev[r]:
                B.append(t)
                r = int(nd[r])
            cur = prev
        assert r == 0 and len(B) == h, (r, len(B), h)
        prod = 1
        for t in B:
            prod *= t
        assert prod % self.P == 0, "witness fails divisibility"
        assert all(x + 1 <= t <= x + self.M for t in B) and len(set(B)) == len(B)
        return h, B

    def h_dfs(self, x, limit=12):
        """independent exact method: iterative deepening, branch on the first unmet prime."""
        items = [(t, self.vec(t)) for t in range(x + 1, x + self.M + 1)]
        items = [(t, v) for t, v in items if any(v)]
        k = len(self.E)

        def rec(res, avail, depth):
            j = next((i for i in range(k) if res[i] > 0), None)
            if j is None:
                return True
            if depth == 0:
                return False
            cands = [it for it in avail if it[1][j] > 0]
            rest = avail
            for it in cands:
                rest = [z for z in rest if z is not it]
                nr = tuple(max(0, res[i] - it[1][i]) for i in range(k))
                if rec(nr, rest, depth - 1):
                    return True
            return False
        for d in range(limit + 1):
            if rec(tuple(self.E), items, d):
                return d
        return None

    def crt(self, residues):
        x = 0
        for p, r in zip(self.primes, residues):
            m = p ** self.e[p]
            Mi = self.Q // m
            x += r * Mi * pow(Mi, -1, m)
        return x % self.Q

    def residues(self, x):
        return [x % (p ** self.e[p]) for p in self.primes]


def star_bound(A):
    """Theorem S (*) for the actual A in S: h <= 2n - min_partition (n_L + n_S + Y + |Lambda|)."""
    M = max(A)
    edges, loops, sing = [], set(), set()
    for a in A:
        f = factor(a)
        if len(f) == 2:
            edges.append(tuple(sorted(f)))
        elif list(f.values()) == [2]:
            loops.add(next(iter(f)))
        else:
            assert list(f.values()) == [1]
            sing.add(a)
    n = len(A)
    deg = {}
    for u, v in edges:
        deg[u] = deg.get(u, 0) + 1
        deg[v] = deg.get(v, 0) + 1
    e = {p: deg.get(p, 0) + (1 if p in sing else 0) for p in set(deg) | sing}
    best = None

    def parts(items):
        if not items:
            yield []
            return
        f, r = items[0], items[1:]
        for p in parts(r):
            yield [[f]] + p
            for i in range(len(p)):
                yield p[:i] + [[f] + p[i]] + p[i + 1:]
    for part in parts(list(range(len(edges)))):
        c0 = {}
        Y = 0
        for cl in part:
            vs = set()
            for i in cl:
                vs.update(edges[i])
            Y += len(vs) - 1
            for q in vs:
                c0[q] = c0.get(q, 0) + 1
        lam = sum(1 for p in e if p * p <= M and p not in loops and e[p] - c0.get(p, 0) >= 2)
        d = len(loops) + len(sing) + Y + lam
        if best is None or d < best:
            best = d
    if not edges:
        best = len(loops) + len(sing) + sum(1 for p in e if p * p <= M and p not in loops and e[p] >= 2)
    return 2 * n - best


def primes_upto(n):
    return [p for p in range(2, n + 1) if all(p % q for q in range(2, int(p ** 0.5) + 1))]


def random_set(rng, MMAX, kind):
    for _ in range(10000):
        M = rng.randint(12, MMAX)
        if kind in ("S0", "S1"):
            if not in_S(M):
                continue
            pool = [a for a in range(2, M) if in_S(a)]
            if kind == "S0":
                if omega(M) == 1:
                    continue
                pool = [a for a in pool if omega(a) == 2]
            if len(pool) < 6:
                continue
            if kind == "S1":
                pr = [a for a in pool if omega(a) == 1]
                if not pr and omega(M) != 1:
                    continue
                for _t in range(50):
                    rest = rng.sample(pool, 6)
                    A = rest + [M]
                    if any(omega(a) == 1 for a in A):
                        return A
                continue
            # bias toward structured sets: half the time use only primes from a small set
            if rng.random() < 0.6:
                fm = list(factor(M))
                ps = [p for p in primes_upto(M // 2) if p not in fm]
                ps = fm + rng.sample(ps, min(len(ps), rng.randint(1, 4)))
                sub = [a for a in pool if set(factor(a)) <= set(ps)]
                if len(sub) >= 6:
                    return rng.sample(sub, 6) + [M]
            return rng.sample(pool, 6) + [M]
        else:  # P: any 7-set with a prime element
            pool = list(range(2, M))
            A = rng.sample(pool, 6) + [M]
            if any(omega(a) == 1 for a in A):
                return A
    raise RuntimeError("no set")


def windows_for(inst, rng, nrand, nhub, climb):
    """yield window offsets x: random, CRT hub windows (1-2 hubs), then a hill-climb from the best."""
    xs = [rng.randrange(inst.Q) for _ in range(nrand)]
    for _ in range(nhub):
        res = [rng.randrange(p ** inst.e[p]) for p in inst.primes]
        for _h in range(rng.choice([1, 1, 2])):
            j0 = rng.randint(1, inst.M)
            H = [i for i in range(len(inst.primes)) if rng.random() < 0.7]
            for i in H:
                p = inst.primes[i]
                m = p ** inst.e[p]
                f = rng.randint(1, inst.e[p])
                # x + j0 == p^f * u (mod p^e), u unit (or 0 if f = e)
                u = rng.randrange(1, p) if f < inst.e[p] else 0
                res[i] = (pow(p, f) * u - j0) % m
        xs.append(inst.crt(res))
    return xs


def hub_window(inst):
    """the Lemma H single-hub window of large-n-lower-opus.md §1: b0 divisible by every prime of A,
    heavy p (p^2 > M): b0 = p(p-1)/2 mod p^2; light q: b0 = q^2 - q mod q^3; I centred at b0."""
    x, mod = 0, 1
    for p in inst.primes:
        if p * p > inst.M:
            r, m = p * (p - 1) // 2, p * p
        else:
            r, m = p * p - p, p ** 3
        # combine x mod `mod` with r mod m
        k = ((r - x) * pow(mod, -1, m)) % m
        x, mod = x + mod * k, mod * m
    b0 = x + mod * 10
    return b0 - (inst.M - 1) // 2 - 1


def evaluate(inst, rng, nrand, nhub, climb, witness=True, extra=()):
    best = -1
    bx = None
    n_eval = 0
    for x in list(extra) + windows_for(inst, rng, nrand, nhub, climb):
        h, _ = inst.h_dp(x, witness=witness)
        n_eval += 1
        if h > best:
            best, bx = h, x
    # hill-climb over per-prime residues
    res = inst.residues(bx)
    for _ in range(climb):
        i = rng.randrange(len(inst.primes))
        p = inst.primes[i]
        old = res[i]
        res[i] = rng.randrange(p ** inst.e[p])
        x = inst.crt(res)
        h, _ = inst.h_dp(x, witness=witness)
        n_eval += 1
        if h >= best:
            if h > best:
                bx = x
            best = h
        else:
            res[i] = old
    return best, bx, n_eval


def mode_selftest():
    rng = random.Random(1)
    t0 = time.time()
    n = 0
    for _ in range(150):
        A = random_set(rng, 40, rng.choice(["S0", "S1", "P"]))
        inst = Inst(A)
        if inst.D is None:
            continue
        for _w in range(3):
            x = rng.randrange(inst.Q)
            h1, _ = inst.h_dp(x)
            h2 = inst.h_dfs(x)
            assert h1 == h2, (A, x, h1, h2)
            n += 1
    print("selftest: DP == DFS on %d (set, window) pairs, M <= 40; witness checked on all; %.1fs" % (n, time.time() - t0))


def mode_random(seed, nsets, MMAX, kind, nrand=6, nhub=10, climb=30):
    rng = random.Random(seed)
    t0 = time.time()
    hist = {}
    worst = None
    viol = 0
    star_viol = 0
    evals = 0
    skipped = 0
    for _ in range(nsets):
        A = random_set(rng, MMAX, kind)
        inst = Inst(A)
        if inst.D is None:
            skipped += 1
            continue
        best, bx, ne = evaluate(inst, rng, nrand, nhub, climb, extra=[hub_window(inst)])
        evals += ne
        hist[best] = hist.get(best, 0) + 1
        if best >= 10:
            viol += 1
            print("VIOLATION h >= 10:", A, bx, best)
        if kind in ("S0", "S1"):
            sb = star_bound(A)
            if best > sb:
                star_viol += 1
                print("STAR VIOLATION", A, bx, best, sb)
        if worst is None or best > worst[0]:
            worst = (best, sorted(A), bx)
    print("random kind=%s seed=%d sets=%d (skipped %d, S too large) MMAX=%d windows evaluated=%d"
          % (kind, seed, nsets, skipped, MMAX, evals))
    print("  max-h histogram:", dict(sorted(hist.items())), " h>=10:", viol, " (*)-bound violations:", star_viol)
    print("  a max instance:", worst, " %.1fs" % (time.time() - t0))


def mode_families(seed):
    rng = random.Random(seed)
    fam = {
        # Theorem S table n = 7 record: K_{2,3} on 29,31,37 | 41,43 plus 2*41, M = 1591, h = 9 at the hub window
        "K23+2*41 (S)": [29 * 41, 29 * 43, 31 * 41, 31 * 43, 37 * 41, 37 * 43, 2 * 41],
        # G1 (Entry 3): K_{2,3} on 23,29,31 | 37,41 plus the prime 41, M = 1271, h = 9 (has a prime)
        "G1 K23+41 (prime)": [23 * 37, 23 * 41, 29 * 37, 29 * 41, 31 * 37, 31 * 41, 41],
        # n = 7 maximiser shape of the class-max run: fan 0-1..5 plus 12, 34 (hub 0 = 2? no: realise with primes)
        "fan K1,5+2 edges": [13 * 17, 13 * 19, 13 * 23, 13 * 29, 13 * 31, 17 * 19, 23 * 29],
        "bowtie+pendant": [29 * 31, 29 * 37, 31 * 37, 31 * 41, 31 * 43, 41 * 43, 31 * 47],
        "K4 + 1 loop": [11 * 13, 11 * 17, 11 * 19, 13 * 17, 13 * 19, 17 * 19, 11 * 11],
        "K4-e + 2 loops": [11 * 13, 11 * 17, 11 * 19, 13 * 17, 13 * 19, 11 * 11, 13 * 13],
        "triangle + 3 loops + 1": [17 * 19, 17 * 23, 19 * 23, 17 * 17, 19 * 19, 23 * 23, 2 * 23],
        "K23 + edge on small side": [23 * 37, 23 * 41, 29 * 37, 29 * 41, 31 * 37, 31 * 41, 23 * 29],
        "K5 minus 3": [5 * 7, 5 * 11, 5 * 13, 7 * 11, 7 * 13, 11 * 13, 2 * 13],
        "two triangles": [7 * 11, 7 * 13, 11 * 13, 17 * 19, 17 * 23, 19 * 23, 2 * 23],
        "theta(1,2,3)": [11 * 13, 11 * 17, 17 * 13, 11 * 19, 19 * 23, 23 * 13, 2 * 23],
        "small smooth S": [6, 10, 14, 15, 21, 25, 35],
        "small smooth S2": [4, 6, 9, 10, 15, 25, 22],
        # positive control outside S: F2' u {656}, prime-free, h = 9 on one window (g7-lower-opus §4)
    }
    t0 = time.time()
    for name, A in fam.items():
        assert len(set(A)) == 7
        inst = Inst(A)
        if inst.D is None:
            print("%-26s skipped (S = %d)" % (name, inst.S))
            continue
        hx = hub_window(inst)
        hh, _ = inst.h_dp(hx)
        best, bx, ne = evaluate(inst, rng, 20, 200, 400, extra=[hx])
        sb = star_bound(A) if all(in_S(a) for a in A) else None
        print("%-26s M=%5d S=%6d windows=%5d hub-window h=%d max h found=%d  (*)-bound=%s  prime element=%s"
              % (name, inst.M, inst.S, ne, hh, best, sb, any(omega(a) == 1 for a in A)))
        assert best <= 9
        if sb is not None:
            assert best <= sb
    print("families: done, %.1fs" % (time.time() - t0))


def mode_exhaust(seed, nsets, MMAX, QMAX):
    rng = random.Random(seed)
    t0 = time.time()
    done = 0
    tried = 0
    hist = {}
    nwin = 0
    star_tight = 0
    while done < nsets and tried < 200000:
        tried += 1
        A = random_set(rng, MMAX, rng.choice(["S0", "S0", "S1"]))
        inst = Inst(A)
        if inst.Q > QMAX or inst.D is None:
            continue
        seen = set()
        best = -1
        for x in range(inst.Q):
            pat = tuple(inst.vec(t) for t in range(x + 1, x + inst.M + 1))
            if pat in seen:
                continue
            seen.add(pat)
            h, _ = inst.h_dp(x, witness=False)
            nwin += 1
            best = max(best, h)
        sb = star_bound(A)
        assert best <= sb, (A, best, sb)
        if best == sb:
            star_tight += 1
        hist[best] = hist.get(best, 0) + 1
        assert best <= 9, A
        done += 1
    print("exhaust seed=%d: %d sets in S (n=7, M<=%d, Q<=%d), all %d distinct window patterns each; max-h histogram %s;"
          " (*)-bound attained on %d sets; %.1fs" % (seed, done, MMAX, QMAX, nwin, dict(sorted(hist.items())),
                                                    star_tight, time.time() - t0))


def random_hub_set(rng, with_prime):
    """adversarial 7-set in S: a random graph with loops on k consecutive primes from a block [P0, ~1.5 P0]
    (so that heavy/light and hub conditions are typical of the extremal constructions), optionally with prime
    elements and one 'small-cofactor' edge 2q or 3q."""
    while True:
        P0 = rng.choice([7, 11, 13, 17, 19, 23, 29, 31])
        block = [q for q in primes_upto(3 * P0) if q >= P0][:rng.randint(3, 6)]
        pairs = list(itertools.combinations(block, 2))
        els = set()
        ne = rng.randint(3, min(7, len(pairs)))
        for u, v in rng.sample(pairs, ne):
            els.add(u * v)
        while len(els) < 7:
            r = rng.random()
            if r < 0.35:
                els.add(rng.choice(block) ** 2)
            elif r < 0.6 and with_prime:
                els.add(rng.choice(block))
            elif r < 0.8:
                els.add(rng.choice([2, 3, 5]) * rng.choice(block))
            else:
                u, v = rng.sample(pairs, 1)[0]
                els.add(u * v)
        A = sorted(els)[:7] if len(els) > 7 else sorted(els)
        if len(A) == 7 and all(in_S(a) for a in A) and (not with_prime or any(omega(a) == 1 for a in A)):
            return A


def mode_hubrand(seed, nsets, with_prime):
    rng = random.Random(seed)
    t0 = time.time()
    hist, viol, sviol, evals, tight = {}, 0, 0, 0, 0
    worst = None
    done = 0
    while done < nsets:
        A = random_hub_set(rng, with_prime)
        inst = Inst(A)
        if inst.D is None:
            continue
        best, bx, ne = evaluate(inst, rng, 4, 12, 60, extra=[hub_window(inst)])
        evals += ne
        done += 1
        hist[best] = hist.get(best, 0) + 1
        sb = star_bound(A)
        if best > sb:
            sviol += 1
            print("STAR VIOLATION", A, bx, best, sb)
        if best == sb:
            tight += 1
        if best >= 10:
            viol += 1
            print("VIOLATION h >= 10:", A, bx, best)
        if worst is None or best > worst[0]:
            worst = (best, A, bx)
    print("hubrand seed=%d sets=%d with_prime=%s windows evaluated=%d" % (seed, nsets, with_prime, evals))
    print("  max-h histogram:", dict(sorted(hist.items())), " h>=10:", viol, " (*)-bound violations:", sviol,
          " (*)-bound attained:", tight)
    print("  a max instance:", worst, " %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    m = sys.argv[1]
    if m == "selftest":
        mode_selftest()
    elif m == "random":
        mode_random(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
    elif m == "families":
        mode_families(int(sys.argv[2]))
    elif m == "hubrand":
        mode_hubrand(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4] == "1")
    elif m == "exhaust":
        mode_exhaust(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))
