#!/usr/bin/env python3
"""Rigorous decimal upper bound on R^(1/(2N)) from the hex double printed by `tubecheck cert`.

usage: python3 kappa_bound.py R_UPPER_HEX a B [digits]
Finds the smallest decimal d with `digits` decimals such that d^(2N) >= R exactly
(Fraction arithmetic), so kappa_3 <= R^(1/2N) <= d.
"""
import sys
from fractions import Fraction


def main():
    Rhex, a, B = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    digits = int(sys.argv[4]) if len(sys.argv) > 4 else 12
    R = Fraction(float.fromhex(Rhex))
    e = 2 * a * B
    scale = 10 ** digits
    k = int(float(R) ** (1.0 / e) * scale) - 2
    while Fraction(k, scale) ** e < R:
        k += 1
    assert Fraction(k - 1, scale) ** e < R <= Fraction(k, scale) ** e
    s = str(k)
    print(f"kappa_3 <= {s[:-digits]}.{s[-digits:]}   (exact check: d^{e} >= R = {float(R)!r})")


if __name__ == "__main__":
    main()
