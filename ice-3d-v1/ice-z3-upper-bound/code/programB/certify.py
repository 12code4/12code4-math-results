"""Turn the exact Collatz-Wielandt output of ice_check into certified bounds.
rho(T) <= max over ALL sectors of (Tv)(a)/v(a)  (exact rationals from C, int128),
rho(T) >= min over the top sector of (Tv)(a)/v(a).
W <= rho^(1/n): certified decimal D (p places, rounded up) with D^n >= bound, exact."""
import sys, re
from fractions import Fraction as F

def iroot_ceil_dec(q, n, p):
    """smallest t with (t/10^p)^n >= q, exact."""
    lo, hi = 0, 1
    while F(hi, 10**p)**n < q: hi *= 2
    while hi - lo > 1:
        mid = (lo + hi)//2
        if F(mid, 10**p)**n >= q: hi = mid
        else: lo = mid
    return hi

def iroot_floor_dec(q, n, p):
    return iroot_ceil_dec(q, n, p) - (0 if F(iroot_ceil_dec(q, n, p), 10**p)**n == q else 1)

def main(fn, p=10):
    txt = open(fn).read()
    n = int(re.search(r"n=(\d+)", txt).group(1))
    ups, top = [], None
    for line in txt.splitlines():
        mm = re.match(r"sector\s+(\d+).*rho~(\S+) CWupper (\d+)/(\d+) CWlower (\d+)/(\d+)", line)
        if mm:
            j, r, a, b, c, d = mm.groups()
            ups.append((F(int(a), int(b)), F(int(c), int(d)), int(j), float(r)))
    U = max(u[0] for u in ups)
    jtop = max(ups, key=lambda u: u[3])
    Lw = jtop[1]
    assert Lw <= U
    tU = iroot_ceil_dec(U, n, p); tL = iroot_floor_dec(Lw, n, p)
    assert F(tU, 10**p)**n >= U and F(tU-1, 10**p)**n < U
    print(f"n={n}  top sector={jtop[2]}  rho in [{float(Lw):.13f}, {float(U):.13f}]  width {float(U-Lw):.2e}")
    print(f"  exact upper  rho <= {U.numerator}/{U.denominator}")
    print(f"  certified    W <= {tU/10**p:.{p}f}   (checked: ({tU}/10^{p})^{n} >= bound)")
    print(f"  rho^(1/n) >= {tL/10**p:.{p}f}  (so this bound cannot be improved beyond that)")

if __name__ == "__main__":
    main(sys.argv[1])
