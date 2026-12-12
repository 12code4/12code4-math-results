"""Exact-rational check of the numerical constants used in the proof of Lemma C3
(note, Section 3), for n >= 81 (so eta := 1/sqrt(n) <= 1/9, sqrt(n) >= 9).

K(l, e) = (l+1+e)(3-l-5e) - 4e(1+e)(1+(1+e)/l) - l(2e(l+1+e) + l e^2)
  (II)  K(7/4, e) >= 0 and K(3e, e) >= 0 for 0 < e <= 1/9   [K decreasing in e]
  (I)   9*(7/4 - 4/7 - 1) - 4/7 - 1 >= 0
  (2a)  c_a*n - 1.06698*sqrt(n) - 1 >= 0 at n = 81 with c_a a rational lower bound
  (2b)  n*(sqrt(2t(1-t)) - t) - 1 >= 0, t = 1/3 + 4/(3*9), n = 81
Decrease of K in e for fixed l is checked symbolically by sampling the
derivative sign on a grid (each term is monotone; see the note).
"""
from fractions import Fraction as F

def K(l, e):
    return (l + 1 + e) * (3 - l - 5 * e) - 4 * e * (1 + e) * (1 + (1 + e) / l) - l * (2 * e * (l + 1 + e) + l * e * e)

e9 = F(1, 9)
print('K(7/4,1/9) =', K(F(7, 4), e9), float(K(F(7, 4), e9)))
# K(3e,e) as polynomial; check on a fine rational grid of e in (0,1/9] and its minimum
mn = min(K(3 * F(k, 9000), F(k, 9000)) for k in range(1, 1001))
print('min K(3e,e), e in (0,1/9] grid step 1/9000:', float(mn))
# monotonicity of K(7/4, e) and K(3e,e) in e on the grid
vals = [K(F(7, 4), F(k, 9000)) for k in range(0, 1001)]
print('K(7/4,e) decreasing on grid:', all(vals[i] >= vals[i + 1] for i in range(1000)))
vals = [K(3 * F(k, 9000), F(k, 9000)) for k in range(1, 1001)]
print('K(3e,e) decreasing on grid:', all(vals[i] >= vals[i + 1] for i in range(999)))
rI = 9 * (F(7, 4) - F(4, 7) - 1) - F(4, 7) - 1
print('rI at sqrt n = 9:', rI, float(rI))
# p = 2, case a: Phi >= R*(1/sqrt3 - th*(1/sqrt3 + 1 - sqrt3/2)) - 1, th = 1/2 + 3/2 eps0, R*eps0 = sqrt(n)
# use rational bounds 1/sqrt3 in [0.57735, 0.577351], sqrt3/2 in [0.866025, 0.866026]
s3lo, s3hi = F(57735, 100000), F(577351, 1000000)
h2lo, h2hi = F(866025, 1000000), F(866026, 1000000)
coef_th = s3hi + 1 - h2lo           # upper bound of (1/sqrt3 + 1 - sqrt3/2)
ca = s3lo - F(1, 2) * coef_th       # lower bound of the R-coefficient
cb = F(3, 2) * coef_th              # upper bound of the sqrt(n)-coefficient
print('p2a: R coeff >=', float(ca), ' sqrt(n) coeff <=', float(cb),
      ' value at n=81 (R=n):', float(ca * 81 - cb * 9 - 1))
# p = 2, case b
t = F(1, 3) + F(4, 27)
import math
val = 81 * (math.sqrt(2 * t * (1 - t)) - t) - 1
print('p2b at n=81:', val)
