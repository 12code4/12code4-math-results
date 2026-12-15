#!/usr/bin/env python3
"""Turn progB raw output into exact reduced fractions and rounded-up decimals."""
import sys
from fractions import Fraction

def ceil_div(a, b): return -((-a) // b)

def dec_up_sig(fr, sig=15):
    """decimal string of fr rounded UP (toward +inf) to `sig` significant digits"""
    if fr == 0: return "0"
    p, q = fr.numerator, fr.denominator
    # exponent e with 10^e <= fr < 10^(e+1)
    e = len(str(p // q)) - 1 if p >= q else -len(str(q // p))
    while Fraction(10)**e > fr: e -= 1
    while Fraction(10)**(e+1) <= fr: e += 1
    k = sig - 1 - e          # scale so that the integer has `sig` digits
    if k >= 0: m = ceil_div(p * 10**k, q)
    else: m = ceil_div(p, q * 10**(-k))
    s = str(m)
    if len(s) > sig:          # rounding carried to an extra digit (e.g. 9.99.. -> 10.0..)
        e += 1; k -= 1; m = ceil_div(m, 10); s = str(m)
    # place decimal point: value = m * 10^(-k)
    if k <= 0: return s + "0"*(-k)
    if len(s) > k: return s[:-k] + "." + s[-k:]
    return "0." + "0"*(k-len(s)) + s

def root_up(fr, n, decimals=10):
    """smallest x = M/10^decimals with x^n >= fr"""
    p, q = fr.numerator, fr.denominator
    S = 10**decimals
    # float guess then fix exactly
    import math
    g = int(math.floor((p/q)**(1.0/n) * S)) - 5
    g = max(g, 0)
    while (g**n) * q < p * S**n: g += 1
    while g > 0 and ((g-1)**n) * q >= p * S**n: g -= 1
    s = str(g).rjust(decimals+1, "0")
    return s[:-decimals] + "." + s[-decimals:]

def parse_raw(fn):
    D = {"sectors": {}}
    for line in open(fn):
        if line.startswith("#"): continue
        w = line.split()
        if not w: continue
        if w[0] == "sector":
            p = int(w[1]); kv = dict(zip(w[2::2], w[3::2]))
            X = int(kv["X_hex"], 16); V = int(kv["V"])
            D["sectors"][p] = dict(count=int(kv["count"]), argmax=int(kv["argmax"]), X=X, V=V)
        else:
            D[w[0]] = w[1:]
    return D

PR1 = 2**61 - 1; PR2 = 2**63 - 25

def report(fn):
    D = parse_raw(fn)
    n = int(D["n"][0])
    lines = []
    # exact re-check of the CRT range: (TV)(b) <= maxV * Q^(n/2) < modulus product
    nm, maxV, Q = int(D["moduli"][0]), int(D["moduli"][2]), int(D["moduli"][4])
    prod = 2**64 * PR2 * (PR1 if nm == 3 else 1)
    assert maxV**2 * Q**n < prod**2, "CRT range check failed"
    lines.append(f"CRT range check: maxV^2*Q^n < (modulus product)^2 holds exactly (moduli={nm}, Q={Q}, maxV={maxV})")
    best = None
    lines.append("sector  count  argmax_b  max_ratio_exact  max_ratio_dec_up15")
    for p in sorted(D["sectors"]):
        s = D["sectors"][p]
        fr = Fraction(s["X"], s["V"])
        lines.append(f"{p} {s['count']} {s['argmax']} {fr.numerator}/{fr.denominator} {dec_up_sig(fr)}")
        if best is None or fr > best[0]: best = (fr, p, s["argmax"])
    fr, p, b = best
    lines.append(f"overall_max {fr.numerator}/{fr.denominator} (sector {p}, b={b})")
    lines.append(f"overall_max_dec_up15 {dec_up_sig(fr)}")
    lines.append(f"overall_max_pow_1_over_n_up10 {root_up(fr, n)}   (n={n})")
    return D, lines, best

if __name__ == "__main__":
    D, lines, best = report(sys.argv[1])
    print("\n".join(lines))
