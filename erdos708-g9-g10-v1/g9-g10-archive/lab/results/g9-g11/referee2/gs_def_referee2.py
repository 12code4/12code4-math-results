"""Referee 2 (2026-12-13): GS(L; r) straight from Definition W' (preprint Def. 2.2), no code reused.
d is W'-packable at (r, 2) relative to L iff d | q_1..q_s p_1..p_m, s + m <= 2, q composite, sorted
decreasingly floor(L/q_(i)) >= r + i.  Packability is monotone in L, so we compute
Lstar(d) = least L >= d at which d is packable, by enumerating every admissible piece list:
  s=0: Omega(d) <= 2                                   -> Lstar = d
  s=1: q composite, L >= (r+1) q, d | q or d | q p     -> Lstar = max(d, (r+1) q)
  s=2: q1 >= q2 composite, L >= max((r+1) q1, (r+2) q2), d | q1 q2
Only q with (r+1) q <= Lmax matter (Lmax = r(r+1)(r+2) + margin), so the enumeration is finite.
Then GS(L; r) = {d <= L : L < Lstar(d)}.  Also prints H_p tables (own implementation) and compares
with a prep file of gx_prep_claude.py.
usage: python3 gs_def_referee2.py r n prepfile [Lmax_extra]"""
import sys
r, n, prepf = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
extra = int(sys.argv[4]) if len(sys.argv) > 4 else 200
LMAX = r * (r + 1) * (r + 2) + extra
spf = list(range(LMAX * (r + 2) + 1))
N = len(spf)
for i in range(2, int(N ** 0.5) + 1):
    if spf[i] == i:
        for j in range(i * i, N, i):
            if spf[j] == j: spf[j] = i
def fac(x):
    f = {}
    while x > 1:
        p = spf[x] if x < N else None
        if p is None:
            p = 2
            while x % p: p += 1
        f[p] = f.get(p, 0) + 1; x //= p
    return f
def Omega(x): return sum(fac(x).values())
def divisors_upto(f, lim):
    ds = [1]
    for p, k in f.items():
        ds = [d * p ** j for d in ds for j in range(k + 1) if d * p ** j <= lim]
    return ds
INF = 10 ** 18
Lstar = [INF] * (LMAX + 1)
for d in range(1, LMAX + 1):
    if Omega(d) <= 2: Lstar[d] = d
qs = [q for q in range(4, LMAX // (r + 1) + 1) if Omega(q) >= 2]
primes = [p for p in range(2, LMAX + 1) if spf[p] == p]
# s = 1
for q in qs:
    need = (r + 1) * q
    fq = fac(q)
    for d0 in divisors_upto(fq, LMAX):
        for d in [d0] + [d0 * p for p in primes if d0 * p <= LMAX]:
            v = max(d, need)
            if v < Lstar[d]: Lstar[d] = v
# s = 2
for i, q1 in enumerate(qs):
    for q2 in qs[:i + 1]:          # q2 <= q1
        need = max((r + 1) * q1, (r + 2) * q2)
        if need > LMAX: continue
        f = fac(q1);
        for p, k in fac(q2).items(): f[p] = f.get(p, 0) + k
        for d in divisors_upto(f, LMAX):
            v = max(d, need)
            if v < Lstar[d]: Lstar[d] = v
def GS(L): return [d for d in range(1, L + 1) if L < Lstar[d]]
def Hp(p, e, M):
    # own: k-th largest v_p over [1, M] by level counts, capped at e
    vals = []
    j = 1
    levels = []
    while p ** j <= M: levels.append(M // p ** j); j += 1
    # number of t with v_p(t) >= j is levels[j-1]; sorted values: value v appears levels[v-1]-levels[v] times
    for v in range(len(levels), 0, -1):
        cnt = levels[v - 1] - (levels[v] if v < len(levels) else 0)
        vals += [min(v, e)] * cnt
    s = 0
    for k, v in enumerate(vals, 1):
        s += v
        if s >= e: return k
    return 10 ** 9
# compare with prep
prep = {}
cur = None
for line in open(prepf):
    t = line.split()
    if t[0] == 'M': cur = int(t[1]); prep[cur] = {'G': list(map(int, t[3:])), 'H': []}; assert int(t[2]) == len(t) - 3
    elif t[0] == 'P': prep[cur]['P'] = list(map(int, t[2:]))
    elif t[0] == 'H': prep[cur]['H'].append(list(map(int, t[2:])))
bad = 0; nM = 0; maxL_nonempty = 0
for L in range(2, LMAX + 1):
    G = GS(L)
    if G: maxL_nonempty = L
    want = (L in G and len(G) >= n)
    if want != (L in prep):
        bad += 1; print("MISMATCH presence L=%d mine=%s" % (L, want)); continue
    if not want: continue
    nM += 1
    if G != prep[L]['G']: bad += 1; print("MISMATCH G L=%d mine=%s prep=%s" % (L, G, prep[L]['G']))
    ps = prep[L]['P']
    if any(max(fac(d)) > r for d in G if d > 1): print("non-smooth element in GS at L=%d" % L)
    for p, Hrow in zip(ps, prep[L]['H']):
        if Hrow[0] != 0: bad += 1; print("H0 != 0")
        for e in range(1, len(Hrow)):
            if Hp(p, e, L) != Hrow[e]: bad += 1; print("MISMATCH H L=%d p=%d e=%d" % (L, p, e)); break
        # Emax must reach the n largest exponents' sum
        emax = sum(sorted((fac(d).get(p, 0) for d in G), reverse=True)[:n])
        if len(Hrow) - 1 < emax: bad += 1; print("Emax too small L=%d p=%d" % (L, p))
    if ps != [p for p in primes if p <= r]: bad += 1; print("prime list L=%d" % L)
print("r=%d n=%d LMAX=%d: M checked %d, prep M %d, last L with GS nonempty %d (bound r(r+1)(r+2)=%d), mismatches %d"
      % (r, n, LMAX, nM, len(prep), maxL_nonempty, r * (r + 1) * (r + 2), bad))
