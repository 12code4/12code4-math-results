"""Compare referee GS / H with the session's prep files."""
import sys, time
from ref_gs import packable2, omega_big, H, brute_gs, gs_list
def smooth(d, r):
    for p in range(2, r + 1):
        while d % p == 0: d //= p
    return d == 1
def gs_fast(L, r):
    out = []
    for d in range(1, L + 1):
        # explicit packings that are instances of the definition:
        if omega_big(d) <= 2: continue
        if d * (r + 1) <= L: continue          # d itself one composite piece
        if not packable2(d, L, r): out.append(d)
    return out
def read_prep(fn):
    D = {}; cur = None
    for line in open(fn):
        t = line.split()
        if t[0] == 'M':
            cur = int(t[1]); D[cur] = {'G': list(map(int, t[3:])), 'H': []}
        elif t[0] == 'P': D[cur]['P'] = list(map(int, t[2:]))
        elif t[0] == 'H': D[cur]['H'].append(list(map(int, t[2:])))
    return D
n, r, fn = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
t0 = time.time()
prep = read_prep(fn)
mine = {}
for M in range(2, r * (r + 1) * (r + 2) + 50):
    G = gs_fast(M, r)
    if M in G and len(G) >= n: mine[M] = G
    if M >= r * (r + 1) * (r + 2): assert G == [], (M, G)
print("n r", n, r, "my feasible M:", len(mine), "prep:", len(prep), "same keys:", sorted(mine) == sorted(prep))
bad = [M for M in mine if M in prep and mine[M] != prep[M]['G']]
print("GS mismatches:", bad)
primes = [p for p in range(2, r + 1) if all(p % q for q in range(2, p))]
hb = 0; hn = 0
for M in sorted(prep):
    P = prep[M]['P']; assert P == primes, (P, primes)
    for p, Hl in zip(P, prep[M]['H']):
        for e in range(1, len(Hl)):
            hn += 1
            if H(p, e, M) != Hl[e]: hb += 1; print("H mismatch", M, p, e, H(p, e, M), Hl[e])
print("H entries compared:", hn, "mismatches:", hb, "time %.1fs" % (time.time() - t0))
