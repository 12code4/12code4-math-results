"""Second, independent computation of the Taylor coefficients of Phi(s): exact rational power
series (python-flint fmpq_series) of the analytic form in analytic.py (no sympy, no logs of s).
Usage: python3 series2.py C beta
"""
import sys
from flint import fmpq_series, fmpq, ctx

def K(z, n):
    # ln(1+z)/z for a series z with z(0) = 0: sum_{k<n} (-z)^k/(k+1)
    t = fmpq_series([0]); pw = fmpq_series([1])
    for k in range(n):
        t = t + pw * fmpq(1, k + 1)
        pw = pw * (-z)
    return t

def coeffs(C, beta, n=6):
    ctx.cap = n
    one = fmpq_series([1]); s = fmpq_series([0, 1])
    sigma = one + s * beta
    q = one + s * sigma
    pi_ = (one - s * fmpq(5, 2) + s * s * (2 * C)).inv()
    eps = s * s * pi_ * sigma * q.inv()
    ell = sigma * K(s * sigma, n)
    lam = K(-eps, n)
    nu = pi_ * sigma * lam * (q * ell).inv()
    mu = s * nu
    AE = (q - one) * eps + (one * 2 - eps).inv() * 2
    w = sigma * eps * (one * 2 - eps) * fmpq(1, 2)
    E = (ell * (one - s * 2) + w * K(s * w, n) * nu.inv() - K(mu, n)).exp()
    Phi = nu * AE * q * sigma.inv() * (one + mu).inv() * E
    return Phi.coeffs()[:4]

if __name__ == "__main__":
    f = lambda x: fmpq(*map(int, x.split('/'))) if '/' in x else fmpq(int(x))
    print(coeffs(f(sys.argv[1]), f(sys.argv[2])))
