"""Evaluate Chang--Shrock's improved lower bounds (PRE 91, 052142 (2015)) for comparison.

Honeycomb: lambda_{hc,3,0,1} = largest real root of their cubic (C3)
  l^3 - (q^6-8q^5+28q^4-56q^3+71q^2-58q+26) l^2
      + (q-1)^2 (q^6-10q^5+43q^4-102q^3+144q^2-120q+49) l - (q-1)^4 (q-2)^2 = 0,
  lambda_{hc,2,0,1} = q^4-5q^3+10q^2-10q+5, lambda_{hc,1,0,1} = (q-1)^2 (per two columns),
  W_{l;2,1} = (lambda3/lambda2)^{1/2},  W_{l;1,2} = (lambda3/lambda1)^{1/4}.
  The exponents are our reading of their eqs. (3.4), (3.8); the check below reproduces their
  printed small-y expansions (y = 1/(q-1)) of W/[q(1-1/q)^{3/2}] through y^13 resp. y^12.
Square: W_{l;2,1} = lambda_{sq,3,0,1}/(q^2-3q+3), W_{l;1,2} = (lambda_{sq,3,0,1}/(q-1))^{1/2},
  lambda_{sq,3,0,1} = [(q-2)(q^2-3q+5) + sqrt((q^2-5q+7)(q^4-5q^3+11q^2-12q+8))]/2;
  reproduces their printed q=3 values (5+sqrt17)/6 and R = 0.9809192.
Values are printed to 16 digits; when quoted as previous bounds they are rounded down.
"""
from mpmath import mp, mpf, polyroots, sqrt
mp.dps = 60

def lam_hc3(q):
    q = mpf(q)
    a = q**6-8*q**5+28*q**4-56*q**3+71*q**2-58*q+26
    b = (q-1)**2*(q**6-10*q**5+43*q**4-102*q**3+144*q**2-120*q+49)
    c = (q-1)**4*(q-2)**2
    r = polyroots([1, -a, b, -c], maxsteps=400, extraprec=400)
    return max(x.real for x in r if abs(x.imag) < mpf(10)**-30)

def hc(q):
    q = mpf(q); l3 = lam_hc3(q)
    l2 = q**4-5*q**3+10*q**2-10*q+5; l1 = (q-1)**2
    return sqrt(l2)/(q-1), sqrt(l3/l2), (l3/l1)**mpf(0.25)

def sq(q):
    q = mpf(q)
    l3 = ((q-2)*(q**2-3*q+5)+sqrt((q**2-5*q+7)*(q**4-5*q**3+11*q**2-12*q+8)))/2
    return (q**2-3*q+3)/(q-1), l3/(q**2-3*q+3), sqrt(l3/(q-1))

if __name__ == "__main__":
    print("series check (should stay bounded as q grows):")
    for q in [10, 30, 100]:
        y = 1/mpf(q-1); red = q*(1-1/mpf(q))**mpf(1.5)
        _, w21, w12 = hc(q)
        e21 = 1+y**5/2-y**10/8+y**11+2*y**12+y**13
        e12 = 1+y**5/2-y**10/8+y**11/2+y**12
        print(q, mp.nstr((w21/red-e21)/y**14, 6), mp.nstr((w12/red-e12)/y**13, 6))
    print("sq q=3:", mp.nstr(sq(3)[1], 16), "(5+sqrt17)/6 =", mp.nstr((5+sqrt(17))/6, 16),
          "R_{1,2} =", mp.nstr(sq(3)[2]/(mpf(4)/3)**mpf(1.5), 8))
    for q in [3, 4, 5, 6]:
        print("hc q=%d  W11 %s  W21 %s  W12 %s" % ((q,)+tuple(mp.nstr(v, 16) for v in hc(q))))
    for q in [4, 5, 6]:
        print("sq q=%d  W11 %s  W21 %s  W12 %s" % ((q,)+tuple(mp.nstr(v, 16) for v in sq(q))))
