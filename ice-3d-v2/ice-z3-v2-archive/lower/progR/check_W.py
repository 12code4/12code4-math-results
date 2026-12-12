"""Exact check of the lower bounds of the paper from program R's brackets.
Usage: python3 check_W.py DIR   (DIR holds v44.bin.cw.pkl, v45.bin.cw.pkl, vB.bin.cw.pkl, vB12.bin.cw.pkl
written by cw.py). Checks W >= 2.5206863 (M = 12) and W >= 2.5206840295 (M = 10) in exact rationals."""
import sys, os, pickle
from fractions import Fraction as F
d = sys.argv[1]
ld = lambda f: pickle.load(open(os.path.join(d, f), 'rb'))
L45 = ld('v45.bin.cw.pkl')[0]; U44 = ld('v44.bin.cw.pkl')[1]
UB10 = ld('vB.bin.cw.pkl')[1]; UB12 = ld('vB12.bin.cw.pkl')[1]
print('A45 lower', L45); print('A44 upper', U44); print('B210 upper', UB10); print('B212 upper', UB12)
ok12 = lambda D: D**24 * U44**12 * UB12 <= L45**12   # W^24 >= rho(A45)^12 / (rho(A44)^12 rho(B212))
ok10 = lambda D: D**20 * U44**10 * UB10 <= L45**10   # W^20 >= rho(A45)^10 / (rho(A44)^10 rho(B210))
print('M=12: W >= 2.5206863     :', ok12(F(25206863, 10**7)))
print('M=10: W >= 2.5206840295  :', ok10(F(25206840295, 10**10)), ' (+1e-10 fails:', not ok10(F(25206840296, 10**10)), ')')
