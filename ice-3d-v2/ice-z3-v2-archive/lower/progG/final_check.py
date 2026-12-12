"""Exact check of the lower bound
   log W >= (1/2) [ log rho(A45) - log rho(A44) - (1/10) log rho(B2,10) ],
i.e. W^20 >= rho(A45)^10 / ( rho(A44)^10 * rho(B2,10) ).
Inputs: rigorous L(A45) (lower), U(A44), U(B2,10) (upper) as exact fractions.
Finds the largest 10-decimal D with D^20 * U44^10 * UB <= L45^10."""
from fractions import Fraction as F
import sys, re
def check(L45, U44, UB, label):
    rhs = L45**10 / (U44**10 * UB)
    # largest D = k/10^10 with D^20 <= rhs
    import math
    approx = float(rhs) ** (1/20)
    k = int(approx * 10**10) + 2
    while F(k, 10**10)**20 > rhs: k -= 1
    assert F(k, 10**10)**20 <= rhs < F(k+1, 10**10)**20
    print(f"{label}: W >= {k/10**10:.10f}  (exact: D^20 * U44^10 * UB <= L45^10 with D = {k}/10^10; D+1e-10 fails)")
    return k
if __name__ == "__main__":
    # program H (independent checker, exact int128 Collatz-Wielandt)
    L45 = F(840235694507489596595987443, 16306291225441820)
    U44 = F(26309314056904616708946811, 40905110766239640)
    UB  = F(2592741767721056281085680069, 25526287431745664)
    check(L45, U44, UB, "program H")
    if len(sys.argv) > 1:   # program G: hex doubles from cert/*.txt
        def hx(fn, key):
            t = open(fn).read(); m = re.search(key + r"_HEX (\S+)", t); return F(float.fromhex(m.group(1)))
        check(hx("cert/A45.txt", "LOWER"), hx("cert/A44.txt", "UPPER"), hx("cert/B210.txt", "UPPER"), "program G")

def check12(L45, U44, UB12, label):
    # M = 12: W^24 >= L45^12 / (U44^12 * UB12)
    rhs = L45**12 / (U44**12 * UB12)
    k = int(float(rhs) ** (1/24) * 10**10) + 2
    while F(k, 10**10)**24 > rhs: k -= 1
    assert F(k, 10**10)**24 <= rhs < F(k+1, 10**10)**24
    print(f"{label} (M=12): W >= {k/10**10:.10f}")
    return k
if __name__ == "__main__":
    check12(F(840235694507489596595987443, 16306291225441820),
            F(26309314056904616708946811, 40905110766239640),
            F(2337433246959135684551093697601, 144751454095083936), "program H")
