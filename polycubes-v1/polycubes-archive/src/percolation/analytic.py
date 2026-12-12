"""Analytic form of Phi(s) for the circle bound (no removable singularities, no cancellation).

  sigma = 1 + beta s,  q = 1 + s sigma,  pi = 1/(1 - 5s/2 + 2 C s^2),  p = s pi
  eps = s^2 pi sigma / q,  ell = ln(q)/s = sigma * K(s sigma),  lam = -ln(1-eps)/eps = K(-eps)
  nu = pi sigma lam / (q ell)      (mu = s nu = ln(1/a)/ln q)
  AE = alpha*eps = (q-1) eps + 2/(2-eps)
  Phi = nu*AE*q/sigma / (1+mu) * exp(ell (1-2s)) * exp( ln(1 + s sigma eps (2-eps)/2)/(s nu) - K(mu) )
with K(z) = ln(1+z)/z = sum_k (-z)^k/(k+1), evaluated by a truncated series plus a rigorous tail.
The term ln(1 + s sigma eps(2-eps)/2)/s is written as s sigma eps (2-eps)/2 * K(...) / s
 = sigma eps (2-eps)/2 * K(s sigma eps (2-eps)/2).
"""
from flint import arb, acb, fmpq, ctx

def K(z, N=40):
    # ln(1+z)/z for |z| <= 1/2, ball arithmetic: partial sum + tail bound |z|^N/(N+1)/(1-|z|)
    r = abs(z).upper()
    assert r < arb(0.5)
    t = acb(0)
    for k in reversed(range(N)):
        t = t * (-z) + acb(fmpq(1, k + 1))
    tail = arb(r) ** N / (N + 1) / (1 - arb(r))
    tb = arb(0, tail.upper())
    return t + acb(tb, tb)

def phi_an(s, C, beta):
    one = acb(1)
    sigma = one + beta * s
    q = one + s * sigma
    pi_ = one / (one - fmpq(5, 2) * s + 2 * C * s * s)
    eps = s * s * pi_ * sigma / q
    ell = sigma * K(s * sigma)
    lam = K(-eps)
    nu = pi_ * sigma * lam / (q * ell)
    mu = s * nu
    AE = (q - one) * eps + 2 / (2 - eps)
    w = sigma * eps * (2 - eps) / 2
    E1 = (ell * (one - 2 * s)).exp()
    E2 = (w * K(s * w) / nu - K(mu)).exp()
    return nu * AE * q / sigma / (one + mu) * E1 * E2
