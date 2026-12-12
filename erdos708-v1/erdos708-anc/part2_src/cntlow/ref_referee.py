# Referee's own check of the new counting row (TRI + LOC + P2/Ch/S1), written from the note, not from cnt.py/ref_cnt.py.
import sys
from fractions import Fraction as F
from math import gcd, ceil
def lcm(a,b): return a*b//gcd(a,b)
# all triples v1<v2<v3<=121, v3*E exact
tri=[]
for v3 in range(3,122):
  for v2 in range(2,v3):
    for v1 in range(1,v2):
      l12,l13,l23=lcm(v1,v2),lcm(v1,v3),lcm(v2,v3); l=lcm(l12,v3)
      E=F(1,v1)+F(1,v2)+F(1,v3)-F(1,l12)-F(1,l13)-F(1,l23)+F(1,l)
      tri.append((F(v3,v2),F(v3,v1),v3*E))
def kappa(r1,r2):
  k=F(397,144)
  for a,b,e in tri:
    if a<=r2 and b<=r1 and e<k: k=e
  return k
def cap(M,x,X,L):
  # integers in (x,X], level L; least K>=2 with CS>=L or BF>=L, minus 1
  t=-(-M//X)-1
  if t<1: return X-x
  for K in range(2,X-x+1):
    q=K*K//4; hn=X-x-1; hd=x+1
    cs = K*K*t*t*hd >= L*(K*t*hd + K*(K-1)*hd + 2*t*q*hn)
    bf = (K*t - K*(K-1)//2)*hd - t*q*hn >= L*hd
    if cs or bf: return K-1
  return X-x
def capsum(M,a,b,L,r):
  s=0; X=b
  while X>a:
    x=max(a, int(X/r))
    if x>=X: x=X-1
    s+=cap(M,x,X,L); X=x
  return s
def loc_ok(n,M,k):
  if (k-1)*(k+2)<=2*M: return True
  a=2*M//(k+2); b1=k-1; b2=-(-(k+2)//2)-1
  for r in (1.03,1.06,1.1,1.15,1.25):
    N1=capsum(M,a,b1,k-1,r); N2=capsum(M,a,b2,k-1,r) if b2>a else 0
    if 1+N1+N2*(N2+1)//2 <= k-n-1: return True
  return False
c=F(int(sys.argv[1]),100); lo,hi=int(sys.argv[2]),int(sys.argv[3])
bad=[]
for n in range(lo,hi+1):
  M=-(-c.numerator*n*n//c.denominator)
  p2 = M*M >= 32*n*(2*n-1)**2; ch = M**3 >= (2*n)**3*(2*n-1)**2; s1= M*M >= 2*n*(2*n-1)**2
  r1=F((2*n-1)*(n+1),M); r2=F((2*n-1)*(n+3),2*M)
  tr = kappa(r1,r2)*M >= (n+7)*(2*n-1)
  lc = all(loc_ok(n,M,k) for k in range(n+2,2*n+1))
  if not (p2 and ch and s1 and tr and lc): bad.append((n,p2,ch,s1,tr,lc))
print('c',c,'range',lo,hi,'fails',len(bad),'last',bad[-3:] if bad else None)
