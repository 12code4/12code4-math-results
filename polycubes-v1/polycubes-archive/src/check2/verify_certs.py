"""Re-verify the builder's certificates (x, B, q) with the checker's own code:
x * F(P, r) <= B * q^k for every slot structure with P + r <= d - 1.
Usage: python3 verify_certs.py ../../results/certs-d2-12.json"""
import json, sys, time
from gmpy2 import mpq
from c2core import F_struct, K_upper, E_LO


def check(cert):
    d = cert["d"]
    q, B, x = mpq(cert["q"]), mpq(cert["B"]), mpq(cert["x"])
    assert q >= 1 and B > 0 and x > 0
    W = B * q ** (2 * d - 2)
    worst = (mpq(0), None)
    n = 0
    for P in range(d):
        for r in range(d - P):
            k = 1 + 2 * P + r
            ratio = x * F_struct(W, q, P, r) / (B * q**k)
            n += 1
            if ratio > worst[0]:
                worst = (ratio, (k, P, r))
            if ratio > 1:
                return False, n, worst, None
    lam = 1 / x
    stated = mpq(cert["bound_1_over_x"])
    assert stated >= lam, "stated decimal is below 1/x"
    return True, n, worst, K_upper(d, stated)


if __name__ == "__main__":
    certs = json.load(open(sys.argv[1]))
    t0 = time.time()
    print("d  structures  ok  worst ratio (k,P,r)          lambda_d <=   K_d <=   K_d <= 3")
    allok = True
    for c in certs:
        ok, n, worst, K = check(c)
        allok &= ok and K <= 3
        print(f"{c['d']:2d} {n:6d}     {ok}  {float(worst[0]):.12f} {worst[1]}   {c['bound_1_over_x']:>18s}  {float(K):.4f}  {K <= 3}")
    print("all certificates verified and K <= 3:", allok, f"({time.time()-t0:.1f} s)")
