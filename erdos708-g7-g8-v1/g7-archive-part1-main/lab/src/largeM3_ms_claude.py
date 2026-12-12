#!/usr/bin/env python3
"""largeM3_ms_claude.py -- g(7), large-M lane 3 (Claude Opus 5.5 agent, 2026-11-28).  stdlib only.

Lemma MS via the cascade pair statement (no pair {x, z} of an h = 10 set has xz W'-packable at (6, 3)).
See notes/g7-largeM3-2026-11-claude.md.

  Lemma SM : two elements x != z with primes a | x, c | z, 9x/M <= a <= sigma, 9z/M <= c <= sigma pack as
             (x/a)(z/c)(ac).  Hence (with NF) every element is (7-smooth) * (<= 2 band primes).
  Lemma 7S : an element x = s*p or x = s (s 7-smooth, p band) packs with every z = s'*(band part), M >= 30625.

modes
  unit NTRIALS SEED          random instances of the SM and 7S constructions: explicit pieces pass the W' caps and
                             the refereed kap_zk (l3_zv_claude) is <= 3; plus exact pair test == kap_zk
  mid MLO MHI W NW CAP       per-M exhaustive check of Lemma MS (structure + pair graph + NF filters) for every M in
                             [MLO, MHI] with M = W mod NW; logs to results/largeM3_claude/mid_*.log; CPU ledger cap
  thr MLO MHI                where the analytic constructions alone fail (diagnostic)
"""
import sys, os, math, time, random, itertools, glob
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import l3_zv_claude as Z

RES = os.path.join(HERE, '..', 'results', 'largeM3_claude')
SMALL = (2, 3, 5, 7)


def isprime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def isband(p, M):
    """sigma < p < 7 sigma, sigma = sqrt(M/7):  7 p^2 > M and p^2 < 7 M"""
    return 7 * p * p > M and p * p < 7 * M


def w_ok(pcs, M, h=6):
    """explicit W' check of a list of pieces at (h, len): 1 and primes free, composite pieces sorted descending
    q_(i) <= M / (h + i), i = 1, 2, ..."""
    comp = sorted([q for q in pcs if q > 1 and not isprime(q)], reverse=True)
    return all(q * (h + 1 + i) <= M for i, q in enumerate(comp))


def divisors_of(f):
    ds = [1]
    for p, e in f.items():
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return ds


def split(n):
    """n -> (7-smooth part as dict, list of the other prime factors with multiplicity)"""
    f = Z.fac(n)
    s = {p: e for p, e in f.items() if p in SMALL}
    rest = sorted(p for p, e in f.items() if p not in SMALL for _ in range(e))
    return s, rest


def pair_pack_struct(fs, bands, M):
    """exact (6,3) W'-packability of N = S * prod(bands), S given as a 7-smooth dict, bands = primes > sigma
    (each composite piece holds <= 1 band unit, since two band units exceed M/7).  Equal to kap_zk(N, 6, M) <= 3
    for such N (tested in 'unit')."""
    k = len(bands)
    if k > 3:
        return False
    ds = divisors_of(fs)
    S = 1
    for p, e in fs.items():
        S *= p ** e
    b = list(bands) + [1] * (3 - k)
    for t1 in ds:
        v1 = t1 * b[0]
        if v1 * 7 > M and not (t1 == 1 or (b[0] == 1 and isprime(t1))):
            continue
        r1 = S // t1
        for t2 in ds:
            if r1 % t2:
                continue
            t3 = r1 // t2
            if w_ok([v1, t2 * b[1], t3 * b[2]], M):
                return True
    return False


# ------------------------------------------------------------------ unit tests
def unit(nt, seed):
    rng = random.Random(seed)
    st = Counter()
    t0 = time.process_time()

    def rprime(lo, hi):
        lo = max(2, lo)
        for _ in range(10000):
            p = rng.randint(lo, max(lo, hi))
            if isprime(p):
                return p
        return None

    def rsmooth(lo, hi):
        """random 7-smooth number in [lo, hi] (or None)"""
        for _ in range(200):
            v = 1
            while v < lo:
                v *= rng.choice((2, 2, 2, 3, 3, 5, 5, 7))
            if v <= hi:
                return v
        return None

    for _ in range(nt):
        M = rng.randint(4732, 2 * 10 ** 6)
        sig = math.sqrt(M / 7)
        # ---- Lemma SM: x with a prime a in [9x/M, sigma], z with c in [9z/M, sigma]
        xs = []
        for _ in range(2):
            while True:
                y = rng.randint(M // 7 + 1, M)
                f = Z.fac(y)
                cand = [a for a in f if 9 * y <= a * M and a * a * 7 <= M]
                if cand and len(f) + sum(f.values()) > 2:
                    xs.append((y, rng.choice(cand)))
                    break
        (x, a), (z, c) = xs
        if x != z:
            st['sm'] += 1
            pcs = [x // a, z // c, a * c]
            ok = w_ok(pcs, M)
            k = Z.kap_zk(Z.mul([Z.fac(x), Z.fac(z)]), 6, M)
            if not ok or k > 3:
                st['SM_VIOL'] += 1
                print('SM_VIOL', M, x, a, z, c, ok, k)
        # ---- Lemma 7S, case A: x = s*p (or s), z = s'*p'*q' (beta 2), M >= 30625
        if M >= 30625:
            p = rprime(int(sig) + 1, int(7 * sig))
            withp = rng.random() < 0.8
            if withp:
                s = rsmooth(M // (7 * p) + 1, M // p)
                x = s * p if s else None
            else:
                s = rsmooth(M // 7 + 1, M)
                x = s
            sp = rng.randint(1, 6)
            p1 = rprime(int(sig) + 1, int(math.sqrt(M / sp)))
            q1 = rprime(p1, M // (sp * p1)) if p1 else None
            if x and p1 and q1 and isband(p1, M) and isband(q1, M) and sp * p1 * q1 <= M and \
                    (not withp or isband(p, M)) and sp * p1 * q1 != x and x > M // 7:
                z = sp * p1 * q1
                st['7sA'] += 1
                # explicit construction: t in {7,8,9,10,12,15,25} dividing s
                t = next(d for d in (7, 8, 9, 10, 12, 15, 25) if s % d == 0)
                pcs = [x // t, t * p1, z // p1]
                ok = w_ok(pcs, M)
                k = Z.kap_zk(Z.mul([Z.fac(x), Z.fac(z)]), 6, M)
                if not ok or k > 3:
                    st['7SA_VIOL'] += 1
                    print('7SA_VIOL', M, x, z, t, ok, k)
            # ---- case B: z = s'*p' or s'
            p2 = rprime(int(sig) + 1, int(7 * sig))
            if rng.random() < 0.7 and isband(p2, M):
                s2 = rsmooth(M // (7 * p2) + 1, M // p2)
                z = s2 * p2 if s2 else None
            else:
                s2 = rsmooth(M // 7 + 1, M)
                z = s2
            if x and z and z != x and z > M // 7 and z <= M and (not withp or isband(p, M)):
                st['7sB'] += 1

                def least(n, lam):
                    return min(d for d in divisors_of(Z.fac(n)) if d * M >= lam)
                a = least(s, 8 * x)          # a >= 8x/M
                c = least(s2, 9 * z)         # c >= 9z/M
                pcs = [x // a, z // c, a * c]
                ok = w_ok(pcs, M) and a * c * 7 <= M
                k = Z.kap_zk(Z.mul([Z.fac(x), Z.fac(z)]), 6, M)
                if not ok or k > 3:
                    st['7SB_VIOL'] += 1
                    print('7SB_VIOL', M, x, z, a, c, ok, k)
        # ---- exact structured pair test vs kap_zk (small M so that both sides are cheap)
        M2 = rng.randint(4732, 40000)
        sig2 = math.sqrt(M2 / 7)
        prs = [q for q in range(int(sig2) + 1, int(7 * sig2) + 1) if isband(q, M2) and isprime(q)]
        ys = []
        for _ in range(2):
            kb = rng.choice((0, 1, 1, 2, 2))
            for _ in range(100):
                bb = sorted(rng.choice(prs) for _ in range(kb))
                B = 1
                for q in bb:
                    B *= q
                s = rsmooth(max(1, M2 // (7 * B) + 1), M2 // B)
                if s and s * B > M2 // 7 and (s > 1 or kb == 2):
                    ys.append((s * B, bb))
                    break
        if len(ys) == 2 and ys[0][0] != ys[1][0]:
            (x, bx), (z, bz) = ys
            fs = {}
            for y in (x, z):
                for p, e in Z.fac(y).items():
                    if p in SMALL:
                        fs[p] = fs.get(p, 0) + e
            mine = pair_pack_struct(fs, sorted(bx + bz), M2)
            ref = Z.kap_zk(Z.mul([Z.fac(x), Z.fac(z)]), 6, M2) <= 3
            st['exact'] += 1
            st['exact_pack'] += int(ref)
            if mine != ref:
                st['EXACT_MISMATCH'] += 1
                print('EXACT_MISMATCH', M2, x, z, mine, ref)
    print('# unit %d seed %d: %s cpu %.1f s' % (nt, seed, dict(sorted(st.items())), time.process_time() - t0))


# ------------------------------------------------------------------ per-M exhaustive check (middle range)
def ledger_total():
    tot = 0.0
    for fn in glob.glob(os.path.join(RES, 'cpu_*.txt')):
        with open(fn) as fh:
            for line in fh:
                if line.strip() and not line.startswith('#'):
                    tot += float(line.split()[0])
    return tot


class Elt:
    __slots__ = ('y', 'f', 'fs', 'bands', 'beta', 'smx')

    def __init__(self, y, M, spf):
        f = {}
        n = y
        while n > 1:
            p = spf[n]
            f[p] = f.get(p, 0) + 1
            n //= p
        self.y, self.f = y, f
        self.fs = {p: e for p, e in f.items() if p in SMALL}
        self.bands = sorted(p for p, e in f.items() if p not in SMALL for _ in range(e))
        self.beta = len(self.bands)
        # Lemma SM flag: a prime a | y with 9y/M <= a <= sigma (a^2 * 7 <= M)
        self.smx = any(9 * y <= a * M and 7 * a * a <= M for a in f)


def structured(y, M, spf):
    """y = (7-smooth) * (<= 2 band primes), composite.  Returns Elt or None."""
    n = y
    cnt = 0
    om = 0
    while n > 1:
        p = spf[n]
        n //= p
        om += 1
        if p in SMALL:
            continue
        if not isband(p, M):
            return None
        cnt += 1
        if cnt > 2:
            return None
    if om < 2:
        return None
    return Elt(y, M, spf)


def pack2(e1, e2, M):
    fs = dict(e1.fs)
    for p, e in e2.fs.items():
        fs[p] = fs.get(p, 0) + e
    return pair_pack_struct(fs, e1.bands + e2.bands, M)


def check_M(M, spf, st, out, tlim=600.0):
    """Lemma MS at M: no 7-set with max M satisfying NF + SM structure + the cascade pair statement and having an
    element of beta <= 1.  Returns a status string."""
    t0 = time.process_time()
    eM = structured(M, M, spf)
    if eM is None:
        return 'NOSTRUCT'
    C = []
    for y in range(M // 7 + 1, M):
        e = structured(y, M, spf)
        if e is not None:
            C.append(e)
    Zs = [e for e in C if not pack2(e, eM, M)]
    st['cand'] += len(C)
    st['zcand'] += len(Zs)
    if eM.beta == 2:
        seeds = [i for i, e in enumerate(Zs) if e.beta <= 1]
        if not seeds:
            return 'NOSEED |C|=%d |Z|=%d' % (len(C), len(Zs))
    n = len(Zs)
    cache = {}

    def nonpack(i, j):
        key = (i, j) if i < j else (j, i)
        v = cache.get(key)
        if v is None:
            v = not pack2(Zs[i], Zs[j], M)
            cache[key] = v
        return v
    leaves = 0
    surv = []
    roots = seeds if eM.beta == 2 else [None]
    for r in roots:
        if r is None:
            pool = list(range(n))
            chosen0 = []
        else:
            pool = [j for j in range(n) if j != r and not (Zs[j].beta <= 1 and j < r) and nonpack(r, j)]
            chosen0 = [r]
        if len(pool) + len(chosen0) < 6:
            continue

        def rec(chosen, cands, smcount):
            nonlocal leaves
            if len(chosen) == 6:
                leaves += 1
                A = [Zs[i] for i in chosen] + [eM]
                # NF2': primes >= 7 in >= 3 elements
                cnt = Counter(p for e in A for p in e.f if p >= 7)
                if any(c < 3 for c in cnt.values()):
                    st['leaf_nf2p'] += 1
                    return
                ys = [e.y for e in A]
                if not nf_ok_local(ys, M, [e.f for e in A]):
                    st['leaf_nf02'] += 1
                    return
                surv.append(tuple(sorted(ys)))
                return
            if time.process_time() - t0 > tlim:
                raise TimeoutError
            need_more = 6 - len(chosen)
            for k, j in enumerate(cands):
                if len(cands) - k < need_more:
                    break
                sm = smcount + Zs[j].smx
                if sm > 1:
                    continue
                nc = [i for i in cands[k + 1:] if nonpack(j, i)]
                rec(chosen + [j], nc, sm)
        try:
            rec(chosen0, pool, eM.smx + (Zs[r].smx if r is not None else 0))
        except TimeoutError:
            return 'TIMEOUT_DFS leaves=%d' % leaves
    st['leaves'] += leaves
    for A in surv:
        out.append(A)
    return 'DONE |C|=%d |Z|=%d seeds=%s leaves=%d surv=%d' % (
        len(C), len(Zs), len(seeds) if eM.beta == 2 else 'M', leaves, len(surv))


def nf_ok_local(A, M, F):
    """NF0 and NF2 (copy of largeM_nfsample_claude.nf_ok, with shared parts computed from factorisations)"""
    n = len(A)

    def shared(i, excl):
        r = 1
        for p, e in F[i].items():
            if any(p in F[j] for j in range(n) if j != i and j not in excl):
                r *= p ** e
        return r
    for i in range(n):
        r = shared(i, ())
        if r == 1 or isprime(r) or r * 9 <= M:
            return False
    for a in range(n):
        for i in range(n):
            if i == a:
                continue
            r = shared(i, (a,))
            if r == 1 or isprime(r) or r * 7 <= M:
                return False
    return True


def mid(mlo, mhi, w, nw, cap):
    os.makedirs(RES, exist_ok=True)
    tag = 'mid_%d_%d_w%dof%d' % (mlo, mhi, w, nw)
    logf = os.path.join(RES, tag + '.log')
    done = set()
    if os.path.exists(logf):
        with open(logf) as fh:
            for line in fh:
                if line.startswith('M '):
                    done.add(int(line.split()[1]))
    spf = list(range(mhi + 1))
    for i in range(2, int(mhi ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, mhi + 1, i):
                if spf[j] == j:
                    spf[j] = i
    t0 = time.process_time()
    st = Counter()
    base = ledger_total()
    cpuf = os.path.join(RES, 'cpu_%s_%d.txt' % (tag, int(time.time())))
    with open(logf, 'a') as fh:
        fh.write('# invocation %s cap %.0f ledger_before %.1f\n' % (time.ctime(), cap, base))
        for M in range(mlo, mhi + 1):
            if M % nw != w or M in done:
                continue
            if base + (time.process_time() - t0) > cap:
                fh.write('# CAP reached before M %d\n' % M)
                break
            out = []
            t1 = time.process_time()
            res = check_M(M, spf, st, out)
            if res != 'NOSTRUCT':
                st[res.split()[0]] += 1
                fh.write('M %d %s cpu %.2f\n' % (M, res, time.process_time() - t1))
                for A in out:
                    fh.write('SURV %d %s\n' % (M, ' '.join(map(str, A))))
            else:
                st['NOSTRUCT'] += 1
                fh.write('M %d NOSTRUCT\n' % M)
            fh.flush()
            with open(cpuf, 'w') as cf:
                cf.write('%.1f %s\n' % (time.process_time() - t0, tag))
        fh.write('# end %s stats %s cpu %.1f\n' % (time.ctime(), dict(sorted(st.items())), time.process_time() - t0))
    with open(cpuf, 'w') as cf:
        cf.write('%.1f %s\n' % (time.process_time() - t0, tag))
    print('#', tag, dict(sorted(st.items())), 'cpu %.1f' % (time.process_time() - t0))


def d7(N):
    """Claim D7: every 7-smooth s >= 7 has a divisor in {7, 8, 9, 10, 12, 15, 25}; and the least divisor >= lam of
    a 7-smooth s >= lam is < 7 lam (lam = 1, 1.5, ..., 9), checked for all 7-smooth s <= N."""
    sm = [1]
    for p in (2, 3, 5, 7):
        out = []
        for v in sm:
            while v <= N:
                out.append(v)
                v *= p
        sm = out
    bad = sum(1 for s in sm if s >= 7 and not any(s % d == 0 for d in (7, 8, 9, 10, 12, 15, 25)))
    viol = 0
    for s in sm:
        ds = divisors_of(Z.fac(s))
        for lam2 in range(2, 19):
            if 2 * s >= lam2:
                d = min(d for d in ds if 2 * d >= lam2)
                if 2 * d >= 7 * lam2:
                    viol += 1
    print('# d7: %d 7-smooth s <= %d; D7 failures %d; least-divisor violations %d' % (len(sm), N, bad, viol))


if __name__ == '__main__':
    if sys.argv[1] == 'd7':
        d7(int(sys.argv[2]))
    elif sys.argv[1] == 'unit':
        unit(int(sys.argv[2]), int(sys.argv[3]))
    elif sys.argv[1] == 'mid':
        mid(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]),
            float(sys.argv[6]) if len(sys.argv) > 6 else 10200.0)
