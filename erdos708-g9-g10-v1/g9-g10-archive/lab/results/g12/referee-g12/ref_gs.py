"""Referee (g12): GS(L; r) and H_p from the definitions, own code.
d in GS(L;r) iff 2<=d<=L and d is NOT W'-packable at (r,2) relative to L.
W'-packable at (r,2): d = a*b (WLOG exact factorisation, pieces shrink to divisors),
pieces equal to 1 or prime are free, composite pieces sorted decreasingly q(1)>=q(2) need
floor(L/q(i)) >= r+i, i.e. L >= (r+i)*q(i).  So packable iff L >= t(d), t(d) = min over
factorisations of the max required threshold (0 if both pieces free).
Output (own format):  G L k d1..dk   then  T p H(0..Emax) lines for primes <= r present.
usage: python3 ref_gs.py n r out_prep  (also prints summary)"""
import sys
from math import comb
def isprime(x):
    if x < 2: return False
    i = 2
    while i * i <= x:
        if x % i == 0: return False
        i += 1
    return True
def thresh(d, r):
    best = None
    a = 1
    while a * a <= d:
        if d % a == 0:
            b = d // a
            comp = sorted([x for x in (a, b) if x > 1 and not isprime(x)], reverse=True)
            t = max([(r + i + 1) * q for i, q in enumerate(comp)], default=0)
            best = t if best is None else min(best, t)
        a += 1
    return best
def vp(x, p):
    v = 0
    while x % p == 0: x //= p; v += 1
    return v
def H(p, e, L):
    # gamma_k = max{j>=0 : floor(L/p^j) >= k}; H = least m with gamma_1+..+gamma_m >= e
    s, m, k = 0, 0, 1
    while s < e:
        j = 0
        while L // p ** (j + 1) >= k: j += 1
        if j == 0 and L < k: raise ValueError
        s += j; m += 1; k += 1
        if j == 0: raise ValueError("H undefined")
    return m
if __name__ == "__main__":
    n, r = int(sys.argv[1]), int(sys.argv[2])
    LMAX = r * (r + 1) * (r + 2)
    t = [None, None] + [thresh(d, r) for d in range(2, LMAX + 1)]
    out = open(sys.argv[3], "w")
    tot = 0; Ms = []
    for L in range(2, LMAX):
        G = [d for d in range(2, L + 1) if t[d] > L]
        if L not in G or len(G) < n: continue
        Ms.append(L); tot += comb(len(G) - 1, n - 1)
        out.write("G %d %d %s\n" % (L, len(G), " ".join(map(str, G))))
        ps = sorted({p for d in G for p in range(2, d + 1) if d % p == 0 and isprime(p)})
        for p in ps:
            emax = sum(sorted((vp(d, p) for d in G), reverse=True)[:n])
            out.write("T %d %s\n" % (p, " ".join(str(H(p, e, L)) if e else "0" for e in range(emax + 1))))
    # also: any L >= LMAX with GS nonempty (sanity of Lemma GS) on a short range
    bad = [L for L in range(LMAX, LMAX + 200) if any(t[d] > L for d in range(2, min(L, LMAX) + 1))]
    print("M values", len(Ms), "min", Ms[0], "max", Ms[-1], "sum C(|GS|-1,n-1) =", tot, "max|GS|",
          max(int(l.split()[2]) for l in open(sys.argv[3]) if l[0] == "G"), "GS nonempty beyond LMAX (partial):", bad[:5])
