#!/usr/bin/env python3
"""Referee 276 fresh: drivers around d4p_ref.py.

  chk.py pf c n0 D table        certified PASS at n0 and certified FAIL at n0 - 1 (first non-certified piece
                                of n0 - 1 whose failure certifies at every grid point)
  chk.py at c D table n1,n2,..  certified PASS at each listed n
Set KEX=1 for S38's row (k <= n + 1), KEX=3 (default) for S44's (k <= n + 3).
"""
import sys
from fractions import Fraction as F
import d4p_ref as R


def pf(c, n0, D, tab):
    ok, _ = R.run_pass(c, n0, D, tab)
    ok1, bad = R.run_pass(c, n0 - 1, D, tab)
    if ok1:
        print(f"  n0-1 = {n0 - 1} PASSES: start is not n0")
        return
    for j in bad:
        if R.run_fail(c, n0 - 1, D, tab, j):
            print(f"  RESULT c={c}: pass at {n0} = {ok}; certified failure at {n0 - 1} (piece {j})")
            return
    print(f"  RESULT c={c}: no piece of {n0 - 1} certified failing at every grid point")


def main():
    cmd, c = sys.argv[1], F(sys.argv[2])
    if cmd == "pf":
        pf(c, int(sys.argv[3]), int(sys.argv[4]), R.load_table(sys.argv[5]))
    elif cmd == "at":
        D, tab = int(sys.argv[3]), R.load_table(sys.argv[4])
        for n in map(int, sys.argv[5].split(",")):
            R.run_pass(c, n, D, tab)


if __name__ == "__main__":
    main()
